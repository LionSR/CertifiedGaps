"""
    Comparison

The finite pressure comparison of `METHOD.md`, Sections 2–4, on a grid of ring lengths and
inverse temperatures. The binary64 search proposes the two lists of rates and a predecessor for
every grid entry; `verify` recomputes every accepted step in interval arithmetic and checks the
strict comparisons. The argument and the layout follow `code/models/spin1_all_lengths`
(`src/Comparison.jl` there), with multiplicity one in space.
"""
module Comparison

using IntervalArithmetic
using CertifiedGaps.ExactArithmetic: RationalBig as Q

"Multiplicity of the second thermal weight (the triplet at the gap) and of the second spatial one."
const THERMAL, SPATIAL = 3, 1

"""
    Grid(start, last, seed, beta, base, tmax)

Even lengths from `start` to `last` (the end ring, of `last` rungs) and inverse temperatures from
`base` to `tmax` in half units, both in steps of about 8 percent, with the seed lengths `seed`,
`2 seed` and the seed inverse temperature `beta` included.
"""
struct Grid
    lengths::Vector{Int}
    times::Vector{Q}
    seed::Int
    beta::Int
end
function mesh(a, b, extra...)
    v = [a]
    while last(v) < b
        push!(v, min(b, max(last(v) + 1, round(Int, last(v) * 27 // 25))))
    end
    return sort!(unique!([v; extra...]))
end
function Grid(start::Int, last::Int, seed::Int, beta::Int, base::Q, tmax::Int)
    iseven(start) && iseven(last) && iseven(seed) && start < seed && 2seed <= last ||
        error("invalid lengths")
    isinteger(2base) && base < beta <= tmax || error("invalid inverse temperatures")
    return Grid(2 .* mesh(start ÷ 2, last ÷ 2, seed ÷ 2, seed),
        mesh(Int(2base), 2tmax, 2beta) .// 2, seed, beta)
end

# If an earlier sum is ≤ 1 + a and its largest weight ≤ 1 + c, the r-th power sum is at most
# (1 + c)^r + m (max(0, a − c)/m)^r when the second weight occurs m times (METHOD.md, Section 2).
function propose_steps(g::Grid, base, band, x, y)
    M, K = length(g.lengths), length(g.times)
    steps = fill((0, 0), M, K)
    a = fill(Inf, M, K)
    a[:, 1] = base
    for j in 2:K, i in 1:M
        n, b = g.lengths[i], Float64(g.times[j])
        c = expm1(n * b * x[i])
        for h in 1:j-1
            t = Float64(g.times[h])
            debit = h == 1 ? band[i, 1] : 0.0
            residual = max(0.0, a[i, h] - debit - expm1(n * t * x[i]))
            z = c + THERMAL * (residual / THERMAL)^(b / t) + (h == 1 ? band[i, j] : 0.0)
            if z < a[i, j]
                a[i, j], steps[i, j] = z, (i, h)
            end
        end
        c = expm1(n * b * y[j])
        c >= a[i, j] && continue
        for h in 1:i-1
            l = g.lengths[h]
            residual = max(0.0, a[h, j] - expm1(l * b * y[j]))
            z = c + SPATIAL * (residual / SPATIAL)^(n / l)
            if z < a[i, j]
                a[i, j], steps[i, j] = z, (h, j)
            end
        end
    end
    return a, steps
end

"Search in binary64 for strict upper bounds on the two lists of pressures."
function search(g::Grid, base, band)
    slack = 1.0001
    x = slack .* log1p.(base) ./ (Float64(g.times[1]) .* g.lengths)
    x[end] = 0.0
    y = fill(x[end-1], length(g.times))
    area = g.lengths * transpose(Float64.(g.times))
    for _ in 1:2000
        a, _ = propose_steps(g, base, band, x, y)
        rates = slack .* log1p.(a) ./ area
        xx = min.(x, vec(minimum(rates; dims = 2)))
        yy = min.(y, vec(minimum(rates; dims = 1)))
        xx == x && yy == y && return Q.(x), Q.(y)
        x, y = xx, yy
    end
    error("no comparison profile found")
end

ball(x) = interval(BigFloat, x)
offset(rate, n, t) = expm1(ball(rate) * n * ball(t))

# Enclose the remainder, with the lower endpoint of the cap in the subtraction.
function tail(a, c, r, m)
    u = max(zero(BigFloat), sup(ball(a) - c))
    iszero(u) && return ball(0)
    return m * exp(ball(r) * log(ball(u) / m))
end

"""
    verify(g, base, band, x, y, steps) -> Matrix{BigFloat}

Recompute the upper bounds `a[i, j]` on F(n_i, t_j) − 1 along the proposed predecessors and
check the strict comparison of both lists of rates. `band[i, j]` encloses the weight at t_j of
the momentum trials of length n_i (zero without trials); it is subtracted on a time step from
the base and added back at the new time (METHOD.md, Lemma 2). Throws on any failure.
"""
function verify(g::Grid, base, band, x, y, steps)
    M, K = length(g.lengths), length(g.times)
    length(x) == M && length(y) == K && length(base) == M || error("wrong grid dimensions")
    all(>=(0), x) && all(>=(0), y) && x[end] == 0 || error("invalid pressure caps")
    all(>=(0), base) || error("invalid base row")
    size(band) == (M, K) || error("invalid band table")
    for i in 1:M
        # Lemma 2 needs a base mass of at most four where weights are subtracted.
        iszero(sup(band[i, 1])) || base[i] <= 3 || error("base mass above four")
    end
    a = zeros(BigFloat, M, K)
    a[:, 1] = base
    for j in 2:K, i in 1:M
        n, b = g.lengths[i], g.times[j]
        h, k = steps[i, j]
        if h == i && 1 <= k < j
            rate, r, m = x[i], b / g.times[k], THERMAL
        elseif k == j && 1 <= h < i
            rate, r, m = y[j], n // g.lengths[h], SPATIAL
        else
            error("invalid predecessor at ($n, $b)")
        end
        c = offset(rate, g.lengths[h], g.times[k])
        direct = h == i && k == 1
        direct && (c += band[i, 1])
        extra = direct ? band[i, j] : ball(0)
        a[i, j] = sup(offset(rate, n, b) + tail(a[h, k], c, r, m) + extra)
    end
    # After a hypothetical common excess is removed, a pressure that attains it would lie
    # strictly below its own cap. The cap of the end ring is exact by definition.
    for i in 1:M-1
        any(j -> a[i, j] < inf(offset(x[i], g.lengths[i], g.times[j])), 1:K) ||
            error("thermal comparison fails at length $(g.lengths[i])")
    end
    for j in 1:K
        any(i -> a[i, j] < inf(offset(y[j], g.lengths[i], g.times[j])), 1:M) ||
            error("spatial comparison fails at inverse temperature $(g.times[j])")
    end
    return a
end

"Upper bounds on the trace excess at the two seed entries (seed, beta) and (2 seed, beta)."
function seed_excess(g::Grid, a)
    k = only(findall(==(g.beta), g.times))
    return ntuple(s -> a[only(findall(==(s * g.seed), g.lengths)), k], 2)
end

"""
    interpolate(g, a, target)

Check Δ_L > target for every even L between the first grid length and the seed length: on each
interval [l, h] of adjacent grid lengths some grid time t has (1 + a(l, t))^{h/l} − 1 <
3 e^{−t target}.
"""
function interpolate(g::Grid, a, target)
    for i in 1:length(g.lengths)-1
        l, h = g.lengths[i], g.lengths[i+1]
        l == g.seed && break
        ok = any(eachindex(g.times)) do j
            r = expm1(ball(h // l) * log1p(ball(a[i, j])))
            sup(r * exp(ball(target) * ball(g.times[j]))) < 3
        end
        ok || error("interpolation fails on [$l, $h]")
    end
    return true
end

end
