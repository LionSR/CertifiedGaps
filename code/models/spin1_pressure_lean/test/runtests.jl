# Unit and regression tests. From the repository root:
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_pressure_lean/test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "PressureLean.jl"))
const P = PressureLean
using .PressureLean.Rules
const R = PressureLean.Rules

big10(k) = big(10)^k

@testset "fixed-point exponentials" begin
    setprecision(BigFloat, 512) do
        for (p, q) in ((0, 1), (1, 3), (7, 2), (39, 1), (2359, 64), (1, 10^12), (40, 1))
            z = BigFloat(p) / q
            @test eLo(false, big(p), big(q)) <= WSC * exp(z) <= eHi(false, big(p), big(q))
            @test eLo(true, big(p), big(q)) <= WSC * exp(-z) <= eHi(true, big(p), big(q))
            # the enclosures are coarse near the end of the range but never worse than 1e-3
            @test eHi(false, big(p), big(q)) - eLo(false, big(p), big(q)) <= 4 + WSC * exp(z) / 1000
        end
        # beyond 40 the lower bound of the decaying exponential is zero
        @test eLo(true, big(41), big(1)) == 0
        @test constsOk()
        @test LN10LO <= WSC * log(BigFloat(10)) <= LN10HI
        @test LN3LO <= WSC * log(BigFloat(3))
    end
end

@testset "small and large exponents" begin
    setprecision(BigFloat, 2048) do
        for (p, q) in ((1, big10(40)), (3, big10(9)), (1, 7), (19, 1))
            z = expm1(BigFloat(p) / q)
            lo, hi = em1Lo(big(p), big(q)), em1Hi(big(p), big(q))
            @test em1Ok(big(p), big(q))
            @test BigFloat(lo[1]) / lo[2] <= z <= BigFloat(hi[1]) / hi[2]
        end
        @test !em1Ok(big(21), big(1))
        for (p, q) in ((630, 1), (7 * 3370, 40), (1, 3), (5000, 7))
            z = exp(-BigFloat(p) / q)
            k, c = eNegLo(big(p), big(q))
            @test BigFloat(c) / (WSC * BigFloat(10)^k) <= z
            @test BigFloat(c) / (WSC * BigFloat(10)^k) >= z * (1 - big"1e-20")
            k, c = eNegHi(big(p), big(q))
            @test z <= BigFloat(c) / (WSC * BigFloat(10)^k)
            @test z * (1 + big"1e-20") >= BigFloat(c) / (WSC * BigFloat(10)^k)
        end
    end
end

@testset "power witnesses" begin
    setprecision(BigFloat, 1024) do
        # 3 (u/3)^r ≤ v with u = 1/1000, r = 27/25
        u = big(1) // 1000
        v = Rational{BigInt}(3 * (BigFloat(u) / 3)^(BigFloat(27) / 25) * (1 + big"1e-12"))
        ku, lu = P.wit_up(u)
        kv, lv = P.wit_down(v)
        ok(three, w) = powOk(three, numerator(u), denominator(u), numerator(w), denominator(w),
            27, 25, ku, lu, kv, lv)
        @test ok(true, v)
        # with multiplicity one the same right side is too small
        @test !ok(false, v)
        # a right side below the power is rejected whatever the witness of v
        w = v * 999 // 1000
        kw, lw = P.wit_down(w)
        @test !powOk(true, numerator(u), denominator(u), numerator(w), denominator(w), 27, 25,
            ku, lu, kw, lw)
        # exponents below one, and negative right sides, are rejected; u ≤ 0 is accepted
        @test !powOk(true, big(1), big(1000), numerator(v), denominator(v), 25, 27, ku, lu, kv, lv)
        @test !powOk(true, big(1), big(1000), big(-1), big(1), 27, 25, ku, lu, kv, lv)
        @test powOk(true, big(-5), big(1), big(0), big(1), 27, 25, 0, big(0), 0, big(0))
    end
end

@testset "rounding" begin
    for v in (big(1) // 3, big(123456789) // big10(300), big(7) // 1, big(2)^200 // 3)
        m, e = P.dec_up(v)
        @test m // big10(e) >= v
        @test m // big10(e) <= v * (1 + 1 // big10(P.TABLE_DIGITS - 1))
    end
    for v in (big(1) // 3, big(123456789) // big10(300), big(1) // big(2)^200)
        m, e = P.sig_up(v)
        @test v <= m // big10(e) <= v * (1 + 1 // big10(P.CHAIN_DIGITS - 1))
        @test ndigits(m) == P.CHAIN_DIGITS
    end
    p, q = P.dec_rate(big(2) // 3)
    @test abs(p // q - 2 // 3) <= 1 // big10(P.RATE_DIGITS)
    @test P.dec_rate(big(0) // 1) == (0, 1)
end

@testset "chain" begin
    c = P.chain()
    @test P.chain_valid(c)
    @test length(c.s) == P.CHAIN_STEPS + 1
    @test c.s[1] == (1, 257) && c.t[1] == (2, 257)
    # the next rate with eight digits is not valid
    @test !P.chain_valid((; c..., r = (c.r[1] + 1, c.r[2])))
    @test P.chain_bound(c) == 350209 // 1000000 > 7 // 20
    @test P.decstr((big(5), 3)) == "5//1000"
    @test P.parse_rational(P.decstr(c.s[1])) == 1 // big10(257)
    # 0.350210 is beyond the rate of the chain
    @test !rateOk(P.CHAIN_RATE_P + 337, P.CHAIN_RATE_Q, P.CHAIN_RATE_K, c.r[1] * big10(c.r[2]))
    @test rateOk(P.RATE_P, P.RATE_Q, P.RATE_K, c.r[1] * big10(c.r[2]))
    setprecision(BigFloat, 512) do
        @test exp(BigFloat(P.SEED.beta) * 7 / 20) <= c.r[1] * BigFloat(10)^c.r[2]
    end
    @test !rateOk(P.RATE_P, P.RATE_Q, P.RATE_K, big10(256))
end

@testset "stored certificate" begin
    cert = P.read_exact_json(P.CERTIFICATE)
    D = P.decode(cert)
    @test P.verify_rules(D)
    @test P.lean_data(D) == read(P.LEAN_DATA, String)
    @test P.encode(D) == Dict(k => cert[k] for k in keys(P.encode(D)))
    @test P.parse_rational(string(cert["chain"]["s"][1])) == 1 // big10(257)
    @test P.parse_rational(string(cert["seed"]["excess_n0"])) < 1 // (2 * big10(257))
    @test P.verify_upstream()
    i, i′, j = P.seed_indices(D)
    @test (i, i′, j) == (69, 79, 62)
    # the checks reject modified data
    bump(row, col, f) = (; D..., tbl = [[(r, c) == (row, col) ? f(a) : a
                                         for (c, a) in enumerate(line)]
                                        for (r, line) in enumerate(D.tbl)])
    # a smaller bound at one grid point breaks the move into it
    D1 = bump(31, 21, a -> (a[1] - a[1] ÷ 1000, a[2]))
    @test !rowOk(true, D1, 30)
    # a larger bound at the seed breaks the seed check
    D2 = bump(i + 1, j + 1, a -> (10 * a[1], a[2]))
    @test !seedOk(D2, i, i′, j, P.SEED.n, 2 * P.SEED.beta, P.SEED.k)
    # with multiplicity one in space the stored table is not accepted
    @test !all(r -> rowOk(false, D, r), 0:length(D.ns)-1)
    # a larger claimed gap fails the interpolation at the shortest lengths
    @test interpAll(D, 7, 20, i, D.cols)
    @test !interpAll(D, 8, 20, i, D.cols)
    # the strict comparisons need a zero rate at the last length only
    @test D.xs[end][1] == 0 && all(x -> x[1] > 0, D.xs[1:end-1])
end
