const OM = S.OddMoments
const IT = S.Interpolation

# Diagnostic diagonalization with the entire twist on the closing bond.
# This uses neither translation reduction nor an equal twist at every site.
function twisted_matrix(n, angle)
    h = zeros(ComplexF64, 3^n, 3^n)
    for code in 0:3^n-1, i in 1:n
        j = mod1(i + 1, n)
        a, b = 3^(i-1), 3^(j-1)
        x, y = code ÷ a % 3, code ÷ b % 3
        h[code+1, code+1] += (x - 1) * (y - 1)
        if x < 2 && y > 0
            next = code + a - b
            v = i == n ? cispi(angle) : 1
            h[code+1, next+1] += v
            h[next+1, code+1] += conj(v)
        end
    end
    return Hermitian(h)
end

@testset "odd twists and signed third moment" begin
    c = S.Couplings(0 // 1)
    for n in (3, 5)
        rings = B.TraceTable.RingData(n, ntuple(g -> B.TwistedRings.full_levels(n, c, g), 3))
        for (g, angle) in enumerate((0, 1, 2//3))
            levels = rings.levels[g]
            spectrum = sort!([x for b in levels for x in b.center for _ in 1:b.multiplicity])
            @test length(spectrum) == 3^n
            @test maximum(abs.(spectrum - eigvals(twisted_matrix(n, angle)))) < 1e-10
            if (n, g) == (3, 1)
                # H₃ = (S_total² - 6)/2, with a singlet and three triplets.
                @test count(b -> abs(b + 3) < 1e-10, spectrum) == 1
                @test count(b -> abs(b + 2) < 1e-10, spectrum) == 9
            end
        end
        z = S.trace_bounds(rings, Q(2), Q(0))
        @test B.TraceTable.sector_bounds(z)[3][2] < 0
    end
end

@testset "two-sided moment bounds and odd Hermite majorants" begin
    # Deliberately include negative eigenvalues of larger modulus than
    # the largest positive one. No sign hypothesis on the odd powers.
    for sign in (-1, 1), n in (11, 13)
        v = (sign * Q(1, 10)) .* [-9, -6, -2, 1, 4, 7]
        moment(k) = sum(v .^ k)
        data = Dict(k => (moment(k), moment(k)) for k in 4:n+1 if k != n)
        lo, hi = OM.next_bounds(data, n)
        @test lo <= moment(n) <= hi
    end
    for v in (Q(4, 5), Q(1001763, 10^6)), nodes in OM.NODES, n in (15, 17, 95)
        r = OM.majorant(n, v, nodes)
        @test all(iszero, r[1:4])
        @test evalpoly(v, r) == v^n
        for x in Q.(nodes, 1000)
            @test evalpoly(x, r) == x^n
        end
        for x in Q.(-20:16, 20)
            @test x^n <= evalpoly(x, r)
        end
    end
    @test_throws ErrorException OM.majorant(16, Q(1), OM.NODES[1])
end

@testset "hypothetical low state inside and outside a momentum pair" begin
    t, d = C.ball(10), C.ball(0)
    h = exp(-t * C.ball(S.CLAIM))
    # A multiplet at threshold costs 6h. At most 5h may be credited
    # against those states, even if a trial has a lower energy.
    @test_throws ErrorException IT.gap_test(6h, d, t, S.CLAIM, [S.CLAIM])
    @test_throws ErrorException IT.gap_test(C.ball(1), d, t, S.CLAIM, [])
    b = exp(-t * C.ball(2//5))
    @test IT.gap_test(6h, d, t, S.CLAIM, [2//5]) > 1
    @test IT.gap_test(6b + h, d, t, S.CLAIM, [2//5]) >= 1
    @test IT.gap_test(6b + h/2, d, t, S.CLAIM, [2//5]) < 1
    @test IT.check_tail(S.CLAIM)
    @test_throws ErrorException IT.check_tail(Q(2, 5))
end

@testset "interpolation with a negative spatial triplet" begin
    # In the shifted normalization take leading modulus one and let
    # the triplet have eigenvalue -3/4 at t, -1/2 at u. The character
    # of the three-dimensional rotation runs from -1 to 3.
    a = zeros(BigFloat, C.M, C.K)
    n = C.START
    j, k = 1, 7
    a[1, j] = 3 * big"0.75"^n
    a[1, k] = 3 * big"0.5"^n
    p, e = IT.budget(a, 1, j, n, n+3, 1, k)
    @test 0 < e <= p
    r = C.TIMES[k] / C.TIMES[j]
    g = 1 - C.ball(e)
    for l in n:n+3, chi in -1:3
        @test 1 + chi * Q(-3, 4)^l <= 1 + Q(p)
        test = g^C.ball(r) + (C.ball(p) + C.ball(e))^C.ball(r)
        @test sup(test) <= 1 + chi * Q(-1, 2)^l
    end
    @test_throws ErrorException IT.budget(a, 1, j, n-1, n, 1, k)
    @test_throws ErrorException IT.budget(a, 1, k, n, n, 1, j)
    a[1, k] = 1
    @test_throws ErrorException IT.budget(a, 1, j, n, n, 1, k)
end
