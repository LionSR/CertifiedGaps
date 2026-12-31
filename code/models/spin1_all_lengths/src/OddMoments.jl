"""Odd spatial power sums and the short-ring trace bounds for both parities."""
module OddMoments

using ..BLBQLiftedSeed.TwistedRings
using ..BLBQLiftedSeed.TraceTable
using ..Sixteen: encode
using CertifiedGaps.ExactArithmetic: parse_rational
using CertifiedGaps.Results: read_exact_json, write_result
using LinearAlgebra

const T = TraceTable
const PATH = joinpath(dirname(@__DIR__), "results", "odd.json")
const PARTIAL = (11, 13)
const COMPLETE = (3, 5, 7, 9)
const SHORT_TIME = Q(9)

function spectra(n, g)
    counts = n == 11 ? (16, 16, 12, 8) : (9, 9, 6)
    return partial_levels(n, Couplings(0 // 1), g;
        howmany = m -> counts[m+1], Mmax = length(counts) - 1)
end

"Write the additional Ritz enclosures needed for signed moments."
function generate(path = PATH)
    data = Dict(string(n) => [encode.(spectra(n, g)) for g in 1:3] for n in PARTIAL)
    write_result(path, data; compact = true)
    return path
end

function decode(data, n, g)
    allowed = Dict((a, b) => d for (a, b, d) in block_list(n, g))
    return map(data[string(n)][g]) do row
        M, m = parse(Int, row["M"]), parse(Int, row["m"])
        r = parse_rational(row["radius"])
        v = parse_rational.(row["centers"])
        r >= 0 && !isempty(v) && Q.(Float64.(v)) == v || error("bad odd Ritz data")
        Levels(Float64.(v), r, pop!(allowed, (M, m)), M, m, false)
    end
end

# A square with leading terms (x^(a+1) ± 2x^a)² bounds either side of
# the unknown moment of order 2a+1. Approximate projections only choose
# lower coefficients. All pairings below are rational inequalities.
function next_bounds(mom, n)
    isodd(n) && n >= 7 || error("expected an odd moment")
    a = n ÷ 2
    exps = 2:a-1
    m(j) = T.middle(mom[j])
    h = [m(i+j) for i in exps, j in exps]
    function estimate(sign)
        b = [m(i+a+1) + 2sign * m(i+a) for i in exps]
        c = T.rational.(-(h \ b))
        p = filter_poly(2, Q[c; 2sign; 1])
        p[n+1] == 4sign || error("bad square")
        p[n+1] = 0
        return pairing_upper(p, mom) / 4
    end
    return -estimate(1), estimate(-1)
end

function set_odd_tail!(r, data, t, shift)
    n = r.n
    tab = Dict(d.n => sector_bounds(trace_bounds(d, t, shift))
        for d in data if 4 <= d.n <= n + 1)
    bounds = ntuple(s -> next_bounds(Dict(i => m[s] for (i, m) in tab), n), 3)
    tail = ntuple(3) do g
        upper = sum(T.scaled(Q(T.CHARACTER[g][s]), bounds[s])[2] for s in 1:3)
        mass = T.listed_weight(r.levels[g], n, t, shift)[1]
        upper >= mass || error("inconsistent odd trace at length $n")
        round_up_to(upper - mass, T.DIGITS)
    end
    r.tail = (t, tail)
    return tail
end

"Extend the even table by odd moments through 13, with certified tail budgets."
function rings(even, shift; full = false)
    data = copy(even)
    stored = full ? nothing : read_exact_json(PATH)
    for n in COMPLETE
        c = Couplings(0 // 1)
        push!(data, RingData(n, ntuple(g -> full_levels(n, c, g), 3)))
    end
    for (n, t) in zip(PARTIAL, (Q(3), Q(4)))
        r = RingData(n, ntuple(g -> full ? spectra(n, g) : decode(stored, n, g), 3))
        set_odd_tail!(r, data, t, shift)
        push!(data, r)
    end
    return data
end

end
