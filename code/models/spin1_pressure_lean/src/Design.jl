# The table of bounds, the witnesses and the chain.

"Round a positive rational up to a decimal `(m, e) = m / 10^e` with `digits` significant digits."
function dec_up(v::Q, digits = TABLE_DIGITS)
    v == 0 && return (big(0), 0)
    e = max(digits - 1 - floor(Int, log10(BigFloat(v))), 0)
    return (cld(numerator(v) * big(10)^e, denominator(v)), e)
end

"A fraction `(p, q)` with `q` a power of ten, within `10^-digits` relative of `v ≥ 0`."
function dec_rate(v::Q, digits = RATE_DIGITS)
    v == 0 && return (big(0), big(1))
    e = max(digits - 1 - floor(Int, log10(BigFloat(v))), 0)
    return (round(BigInt, v * big(10)^e), big(10)^e)
end

"Witness `(k, l)` with `u ≤ 10^k e^{l / WSC}`."
function wit_up(u::Q)
    f = BigFloat(u)
    k = floor(Int, log10(f))
    l = ceil(BigInt, WSC * log(f / BigFloat(10)^k)) + WITNESS_SLACK
    return (k, max(l, big(0)))
end

"Witness `(k, l)` with `10^k e^{l / WSC} ≤ v`."
function wit_down(v::Q)
    f = BigFloat(v)
    k = floor(Int, log10(f))
    l = floor(BigInt, WSC * log(f / BigFloat(10)^k)) - WITNESS_SLACK
    if l < 0
        k -= 1
        l = floor(BigInt, WSC * log(f / BigFloat(10)^k)) - WITNESS_SLACK
    end
    return (k, l)
end

"""
    upstream_inputs(; full = false) -> NamedTuple

The inputs of the comparison, computed by `spin1_all_lengths`: upper bounds `base[i]` on
`e^{-s n t₀} Z_n(t₀) - 1`, upper bounds `energies[n]` on the shifted trial energies, the rates of
its stored certificate, and the moves that its search proposes. Also runs its test
`E₀(N) ≤ -s N` on the ring of `N = 16402` sites (`verify_trials`).
"""
function upstream_inputs(; full = false)
    U = Upstream
    cert = read_exact_json(U.CERTIFICATE)
    x, y = parse_rational.(cert["thermal_rates"]), parse_rational.(cert["spatial_rates"])
    data = U.inputs(; full)
    # as in its `check`: this includes the test of the ground energy at 16402 sites
    U.verify_trials(U.anchor(data, Q(11)))
    base = Q.(U.base_row(U.anchor(data, U.BASE)))
    trials = U.trial_data()
    _, steps = U.Comparison.propose_steps(Float64.(base), Float64.(U.mid.(trials.weights)),
        Float64.(x), Float64.(y))
    energies = Dict(n => Q.(trials.energies[n]) for n in U.LENGTHS if 60 <= n <= 224)
    return (; x, y, base, steps, energies, lengths = collect(U.LENGTHS),
        times = collect(U.TIMES), shift = Q(U.SHIFT))
end

"""
    design(inp) -> NamedTuple

The data of the Lean structure `Data` from the inputs: the first column is `base` rounded up,
and each later entry is the bound of its move, evaluated with the integer exponentials of
`Rules`, inflated and rounded up, with log witnesses for the power. Throws if a condition of
the Lean checker fails.
"""
function design(inp)
    setprecision(BigFloat, 1024) do
        ns, hs = inp.lengths, [Int(2t) for t in inp.times]
        M, K = length(ns), length(hs)
        xs, ys = dec_rate.(inp.x), dec_rate.(inp.y)
        us = [haskey(inp.energies, n) ?
              [(cld(numerator(e) * ENERGY_SCALE, denominator(e)), ENERGY_SCALE)
               for e in inp.energies[n]] : Tuple{BigInt,BigInt}[] for n in ns]
        A = Matrix{Tuple{BigInt,Int}}(undef, M, K)
        steps = Matrix{Any}(undef, M, K - 1)
        for i in 1:M
            A[i, 1] = dec_up(inp.base[i])
        end
        infl = 1 + 1 / BigFloat(INFLATION)
        for j in 2:K, i in 1:M
            h, k = inp.steps[i, j]
            n = ns[i]
            if h == i
                trial = k == 1 && !isempty(us[i])
                q = 2 * xs[i][2]
                pj, pk = xs[i][1] * n * hs[j], xs[i][1] * n * hs[k]
                hi, lo = em1Hi(pj, q), em1Lo(pk, q)
                extra = trial ? bandHi(hs[j], us[i]) // (WSC * big(10)^BANDEXP) : big(0) // 1
                sub = trial ? bandLo(hs[1], us[i]) // WSC : big(0) // 1
                u = decval(A[i, k]) - lo[1] // lo[2] - sub
                rn, rd = hs[j], hs[k]
                kind, pred = trial ? 1 : 0, k - 1
            else
                k == j || error("unexpected move at ($i, $j)")
                q = 2 * ys[j][2]
                pi, pk = ys[j][1] * n * hs[j], ys[j][1] * ns[h] * hs[j]
                hi, lo = em1Hi(pi, q), em1Lo(pk, q)
                extra, sub = big(0) // 1, big(0) // 1
                u = decval(A[h, j]) - lo[1] // lo[2]
                rn, rd = n, ns[h]
                kind, pred = 2, h - 1
            end
            ehi = hi[1] // hi[2]
            if u > 0
                tail = Q(3 * exp(BigFloat(rn) / rd * log(BigFloat(u) / 3)) * infl)
                A[i, j] = dec_up(ehi + extra + tail)
                ku, lu = wit_up(u)
                kv, lv = wit_down(decval(A[i, j]) - ehi - extra)
            else
                A[i, j] = dec_up(ehi + extra)
                ku, lu, kv, lv = 0, big(0), 0, big(0)
            end
            steps[i, j-1] = (kind, pred, ku, lu, kv, lv)
        end
        tbl = [[A[i, j] for j in 1:K] for i in 1:M]
        D = (; ns, hs, xs, ys, tbl, steps = [[steps[i, j] for j in 1:K-1] for i in 1:M], us)
        # the strict comparisons: the column or row with the largest margin
        margin(i, j, r) = begin
            p, q = r[1] * ns[i] * hs[j], 2 * r[2]
            lo = em1Lo(p, q)
            em1Ok(p, q) && lo[1] > 0 || return -Inf
            Float64(BigFloat(lo[1] // lo[2]) / BigFloat(decval(A[i, j])))
        end
        tw = [argmax(j -> margin(i, j, xs[i]), 1:K) - 1 for i in 1:M-1]
        sw = [argmax(i -> margin(i, j, ys[j]), 1:M) - 1 for j in 1:K]
        D = (; D..., tw, sw)
        top = only(findall(==(SEED.n), ns)) - 1
        cols = map(0:top-1) do i
            j = findfirst(j -> interpOk(D, CLAIM..., i, j), 0:K-1)
            isnothing(j) && error("the interpolation fails above $(ns[i+1]) sites")
            j - 1
        end
        D = (; D..., cols)
        verify_rules(D)
        return D
    end
end

"The rows and the column of the seed in the grid (zero-based)."
function seed_indices(D)
    return (only(findall(==(SEED.n), D.ns)) - 1, only(findall(==(2 * SEED.n), D.ns)) - 1,
        only(findall(==(2 * SEED.beta), D.hs)) - 1)
end

"""
    verify_rules(D)

Every condition that the Lean kernel checks on the data `D`; throws on failure.
"""
function verify_rules(D)
    constsOk() || error("the enclosures of log 10 and log 3 fail")
    frameOk(D) || error("frameOk fails")
    gridOk(D) || error("gridOk fails")
    for i in 0:length(D.ns)-1
        rowOk(true, D, i) || error("rowOk fails at row $i")
    end
    i, i′, j = seed_indices(D)
    seedOk(D, i, i′, j, SEED.n, 2 * SEED.beta, SEED.k) || error("seedOk fails")
    interpAll(D, CLAIM..., i, D.cols) || error("the interpolation checks fail")
    c = chain()
    chain_valid(c) || error("the chain is not valid")
    rateOk(RATE_P, RATE_Q, RATE_K, c.r[1] * big(10)^c.r[2]) || error("rateOk fails")
    Q(RATE_K * RATE_P, RATE_Q) == Q(SEED.beta) * Q(CLAIM...) || error("the rate exponent is wrong")
    rateOk(CHAIN_RATE_P, CHAIN_RATE_Q, CHAIN_RATE_K, c.r[1] * big(10)^c.r[2]) ||
        error("rateOk fails for the decimal bound of the chain")
    Q(CHAIN_RATE_K * CHAIN_RATE_P, CHAIN_RATE_Q) == Q(SEED.beta) * Q(CHAIN_CLAIM...) ||
        error("the rate exponent of the decimal bound is wrong")
    return true
end

# --------------------------------------------------------------------------------------- chain
zQ(a, b) = 1 - (1 - b) * (1 - a)^2
fQ(z) = z^2 / (2 * (1 - z)^2)

"Round a positive rational up to `digits` significant digits, as `(m, e) = m / 10^e`."
function sig_up(v::Q, digits = CHAIN_DIGITS)
    guess = ndigits(denominator(v)) - ndigits(numerator(v)) + digits
    for e in guess-2:guess+2
        m = cld(numerator(v) * big(10)^e, denominator(v))
        big(10)^(digits - 1) <= m < big(10)^digits && return (m, e)
    end
    error("rounding failed")
end

"""
    chain() -> NamedTuple

The chain certificate from the seed defects `10^-k` and `2 · 10^-k`: defects `s`, `t` at
`CHAIN_STEPS + 1` scales as `(m, e) = m / 10^e`, the hand-over defect `ε`, and the largest rate
`r = (m, e) = m · 10^e` with eight digits that satisfies `ChainCertificate.Valid`.
"""
function chain()
    s, t = [(big(1), SEED.k)], [(big(2), SEED.k)]
    for _ in 1:CHAIN_STEPS
        push!(s, sig_up(fQ(zQ(decval(s[end]), decval(t[end])))))
        push!(t, sig_up(fQ(zQ(decval(t[end]), decval(s[end])))))
    end
    ε = decval(s[end]) >= decval(t[end]) ? s[end] : t[end]
    e = SEED.k - CHAIN_DIGITS
    lo, hi = big(10)^(CHAIN_DIGITS - 1), big(10)^CHAIN_DIGITS
    ok(m) = chain_valid((; s, t, ε, r = (m, e)))
    ok(lo) || error("no rate")
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        ok(mid) ? (lo = mid) : (hi = mid)
    end
    return (; s, t, ε, r = (lo, e))
end

"The conditions of `CertifiedGaps.ChainCertificate.Valid` (`CertifiedGaps/ChainCheck.lean`)."
function chain_valid(c)
    J = length(c.s) - 1
    s, t, ε, r = decval.(c.s), decval.(c.t), decval(c.ε), c.r[1] * big(10)^c.r[2] // 1
    length(c.t) == J + 1 || return false
    return 0 < r && 0 < ε && ε <= 1 // 100 && s[end] <= ε && t[end] <= ε &&
           r^(2^J) * (5ε) <= 1 && all(j -> s[j] <= 1 && t[j] <= 1, 1:J+1) &&
           all(1:J) do j
               z, z′ = zQ(s[j], t[j]), zQ(t[j], s[j+1])
               z < 1 && fQ(z) <= s[j+1] && z′ < 1 && fQ(z′) <= t[j+1] && r^(2^(j - 1)) * z < 1 - z
           end
end

"""
    chain_bound(c)

The decimal lower bound `CHAIN_CLAIM` on `log r / β₀`, as the Lean theorem `chain_rate_ge`
states it. Throws unless the integer check `rateOk` behind that theorem holds.
"""
function chain_bound(c)
    rateOk(CHAIN_RATE_P, CHAIN_RATE_Q, CHAIN_RATE_K, c.r[1] * big(10)^c.r[2]) &&
        Q(CHAIN_RATE_K * CHAIN_RATE_P, CHAIN_RATE_Q) == Q(SEED.beta) * Q(CHAIN_CLAIM...) ||
        error("the decimal bound of the chain fails")
    return Q(CHAIN_CLAIM...)
end
