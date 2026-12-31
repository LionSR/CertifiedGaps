"""
    Momenta

Variational bounds on translation eigenstates of the finite ring with one insertion tensor
(`METHOD.md`, Section 7). This is `code/models/spin1_all_lengths/src/Momenta.jl` for a cell with
d states and integer charges; the contractions and the error bounds are the same.
"""
module Momenta

using ..Source.TrialEnergy: Ball, _short
using CertifiedGaps.ExactArithmetic: RationalBig as Q
using CertifiedGaps.Recurrence: to_interval
using CertifiedGaps.Results: read_exact_json
using CertifiedGaps.VerifiedSpectra: _gamma, _fnorm, TINY
using LinearAlgebra, IntervalArithmetic

const BITS = 30

"""
    read_trial(path, charge) -> (A, B, q)

Exact dyadic tensors in the physical basis with the cell charges `charge`. The background
tensor obeys A^s_{ij} = 0 unless charge[s] = q_i − q_j, and the insertion B^s_{ij} = 0 unless
charge[s] = q_i − q_j + 1; both rules are checked on every entry.
"""
function read_trial(path, charge)
    data = read_exact_json(path)
    q = parse.(Int, data["charge"])
    w, d = length(q), length(charge)
    1 <= w <= 64 && all(x -> abs(big(x)) <= w, q) || error("invalid virtual charges")
    function tensor(name, extra)
        a = parse.(BigInt, data[name])
        length(a) == d * w^2 && all(x -> abs(x) < big(2)^52, a) || error("invalid tensor")
        v = reshape(ldexp.(Float64.(a), -BITS), w, d, w)
        for i in 1:w, s in 1:d, j in 1:w
            charge[s] == q[i] - q[j] + extra || iszero(v[i, s, j]) ||
                error("tensor $name has an entry of the wrong charge")
        end
        return [v[:, s, :] for s in 1:d]
    end
    return tensor("A", 0), tensor("B", 1), q
end

# All matrices below are blocks; a mixed transfer matrix can be rectangular. The ball product
# uses the inner dimension and the number of output entries.
function plus(a::Ball, b::Ball)
    c = a.center + b.center
    r = a.radius + b.radius + _gamma(1) * (_fnorm(a.center) + _fnorm(b.center))
    return Ball(c, _short(r + length(c) * TINY))
end

function contract(a::Ball, b::Ball)
    p, q = a.center, b.center
    s, t = _fnorm(p), _fnorm(q)
    n = length(p)
    r = _gamma(n + 2) * s * t + n * TINY + s * b.radius + a.radius * (t + b.radius)
    z = Q(dot(transpose(p), q))
    return interval(BigFloat, z - r, z + r)
end

function enclosure(a)
    c = mid.(a)
    return Ball(c, _fnorm(mag.(a .- interval.(c))))
end

function transfer(x, rows, cols)
    a, b = x
    return enclosure([sum(a[s][i, j] * b[s][k, l] for s in eachindex(a))
        for (i, k) in rows, (j, l) in cols])
end

# The pair products are formed in interval arithmetic, so that all their rounding is included
# before the Frobenius balls are built.
function pairs(a, b)
    w = size(a[1], 1)
    return [[sum(x[i, k] * y[k, j] for k in 1:w) for i in 1:w, j in 1:w]
        for x in a for y in b]
end

function bond(x, y, h, rows, cols)
    a, b = pairs(x[1], y[1]), pairs(x[2], y[2])
    c = [sum(h[s, t] .* b[t] for t in eachindex(b)) for s in eachindex(a)]
    return enclosure([sum(a[s][i, j] * c[s][k, l] for s in eachindex(a))
        for (i, k) in rows, (j, l) in cols])
end

# P[j+1] contracts j ordinary cells, H[j+1] sums the shifted bond terms strictly inside them.
# Splitting near the middle controls the radii.
function segment(o, h, rows, n)
    w = length(rows)
    p = [Ball(Matrix(1.0I, w, w), Q(0)), transfer(o, rows, rows)]
    k = bond(o, o, h, rows, rows)
    b = fill(Ball(zeros(w, w), Q(0)), 2)
    for j in 2:n
        l = j ÷ 2
        r = j - l
        push!(p, p[l+1] * p[r+1])
        edge = p[l] * k * p[r]
        push!(b, plus(edge, plus(b[l+1] * p[r+1], p[l+1] * b[r+1])))
    end
    return (; p, b)
end

# A segment that begins with one insertion. W includes the bond to one more ordinary cell
# before it, for the join of two segments.
function marked(x, o, h, rows, cols, a)
    m = transfer(x, rows, cols)
    right = bond(x, o, h, rows, cols)
    left = bond(o, x, h, rows, cols)
    u, v, w = Ball[m], Ball[Ball(zeros(size(m.center)), Q(0))], Ball[left]
    for j in 2:length(a.p)
        push!(u, m * a.p[j])
        push!(v, plus(m * a.b[j], right * a.p[j-1]))
        push!(w, left * a.p[j])
    end
    return (; u, v, w)
end

# Index d + 1: the bra insertion at cell 0 and the ket insertion at cell d. Overlap and energy
# are real and invariant under d -> n − d.
function diagonal!(traces, z, o, h, rows, a)
    t = transfer(z, rows, rows)
    k = plus(bond(z, o, h, rows, rows), bond(o, z, h, rows, rows))
    for (n, (norm, energy)) in traces
        norm[1] += contract(t, a.p[n])
        energy[1] += contract(t, a.b[n]) + contract(k, a.p[n-1])
    end
end

function join!(traces, x, y, o, h, rows, cols, a, b)
    u = marked(x, o, h, rows, cols, b)
    v = marked(y, o, h, cols, rows, a)
    for (n, (norm, energy)) in traces, d in 1:n÷2
        e = n - d
        norm[d+1] += contract(u.u[d], v.u[e])
        # Each of the two joins contributes one bond. At distance one the first join contains
        # both insertions and is counted separately.
        energy[d+1] += contract(u.v[d], v.u[e]) + contract(u.u[d], v.v[e]) +
            contract(u.w[d], v.u[e-1]) +
            (d == 1 ? 0 : contract(u.u[d-1], v.w[e]))
    end
end

"""
    correlations(trial, bond, shift, lengths) -> Dict

Enclosures of the overlaps and of the matrix elements of H + n `shift` between the states with
the insertion at cell 0 and at cell d, for d = 0, …, n/2 and every ring length n of `lengths`.
`bond` is the exact two-cell term (first cell slow).
"""
function correlations(trial, bond_matrix, shift, lengths)
    A, B, q = trial
    all(>=(4), lengths) || error("need rings of at least four cells")
    arrays(n) = fill(interval(BigFloat, 0), 1 + n ÷ 2)
    traces = Dict(n => (arrays(n), arrays(n)) for n in lengths)
    a, b = map(t -> map(x -> interval.(x), t), (A, B))
    o, x, y, z = (a, a), (b, a), (a, b), (b, b)
    h = interval.(bond_matrix) + to_interval(shift) * I
    # In a double layer the difference of the two virtual charges is conserved by O and Z; it
    # increases by one across X and decreases by one across Y.
    block(r) = [(i, j) for i in eachindex(q), j in eachindex(q) if q[i] - q[j] == r]
    width = maximum(q) - minimum(q)
    for r in -width:width
        rows, cols = block(r), block(r + 1)
        isempty(rows) && continue
        p = segment(o, h, rows, maximum(lengths) - 1)
        diagonal!(traces, z, o, h, rows, p)
        # A bond that joins the two marked cells preserves the outer charge even when the
        # intermediate charge r + 1 has no states.
        both = bond(x, y, h, rows, rows)
        for (n, (_, energy)) in traces
            energy[2] += contract(both, p.p[n-1])
        end
        isempty(cols) && continue
        v = segment(o, h, cols, maximum(lengths) - 1)
        join!(traces, x, y, o, h, rows, cols, p, v)
    end
    return traces
end

"Enclosure of the shifted Rayleigh quotient at the momentum π + 2πl/n, 0 < l < n/2, n even."
function rayleigh(traces, n, l)
    iseven(n) && 0 < 2l < n || error("use one representative of an opposite momentum pair")
    a, b = traces[n]
    c = [(-1)^d * (d == 0 || 2d == n ? 1 : 2) * cospi(interval(BigFloat, 2d * l // n))
        for d in 0:n÷2]
    weight = sum(c .* a)
    inf(weight) > 0 || error("trial state not proved nonzero")
    return sum(c .* b) / weight
end

end
