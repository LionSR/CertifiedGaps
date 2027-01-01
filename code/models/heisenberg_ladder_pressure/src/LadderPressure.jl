"""
    LadderPressure

Gap certificates for the two-leg spin-1/2 Heisenberg ladder on every even ring of at least four
rungs, by the finite pressure comparison of `METHOD.md`. The inputs are the enclosed levels and
the trial tensors of `code/models/heisenberg_ladder_lifted_seed`; no new spectrum is computed.

1. `inputs`, `anchor`: upper bounds on the shifted traces at one inverse temperature for every
   ring length, from the twisted traces of the rings of at most 12 rungs and the sector caps.
2. `prepare_trial`, `centered_trace`: the trial state on the end ring has energy below −N s.
3. `Momenta`, `trial_data`: lower bounds on the weights of one-magnon states at other momenta.
4. `Comparison`: the two lists of rates and the upper bounds on the whole grid.
5. `Comparison.interpolate`, `short_rings`, `chain_bound`: the gap on every even ring.
"""
module LadderPressure

using CertifiedGaps: certified_gap_bound
using CertifiedGaps.ExactArithmetic: RationalBig as Q, parse_rational
using CertifiedGaps.Recurrence: rational_gap_chain
using CertifiedGaps.Results
using CertifiedGaps.VerifiedSpectra: _gamma, _fnorm, TINY
using IntervalArithmetic, KrylovKit, LinearAlgebra

const MODEL = dirname(@__DIR__)
const RESULTS = joinpath(MODEL, "results")

include(joinpath(MODEL, "..", "heisenberg_ladder_lifted_seed", "src", "LadderLiftedSeed.jl"))
const Source = LadderLiftedSeed
using .Source.TraceTable: MULTIPLICITY, RingData, trace_bounds, filter_poly, pairing_upper,
    cap_valid, complete
using .Source.TrialEnergy: Ball, trace_product, kron_sum
using .Source.LiftedSeed: propose_filters

include("Comparison.jl")
include("Momenta.jl")
using .Comparison: Grid, ball

"""
    Setup

One certified point: the point `source` of `heisenberg_ladder_lifted_seed` whose levels and trial
tensor are used, the shift `s` per rung proved by the trial state on the end ring, the inverse
temperature `base` of the initial trace bounds, the inverse temperatures `bridge` tried for the
rings below the grid, the grid (`start`, `long`, `seed`, `beta`, `tmax`), the claimed gap, the
two seed defects, and the momentum trials: the grid lengths `band[1]` to `band[2]` use the momenta
π + 2πl/n with 1 ≤ l ≤ ⌈n/`per`⌉ (no trials if the range is empty).
"""
struct Setup
    source::String
    shift::Q
    base::Q
    bridge::Vector{Q}
    start::Int
    long::Int
    seed::Int
    beta::Int
    tmax::Int
    claim::Q
    defects::NTuple{2,Q}
    band::NTuple{2,Int}
    per::Int
end
const PAD = 8
end_ring(p::Setup) = p.long + 2PAD + 2
grid(p::Setup) = Grid(p.start, end_ring(p), p.seed, p.beta, p.base, p.tmax)
source(p::Setup) = Source.POINTS[p.source]

include("points.jl")

certificate_path(id; dir = RESULTS) = joinpath(dir, "certificate_$id.json")
magnon_path(id; dir = RESULTS) = joinpath(dir, "magnon_$id.json")

# ------------------------------------------------------------------ trace bounds
"The rings of the source point with their tail bounds, from the stored or recomputed levels."
function inputs(p::Setup; full = false)
    q = source(p)
    Source.verify_rp(q.coupling)
    data, _ = Source.rings(q, n -> ntuple(3) do g
        full ? Source.compute_levels(q.coupling, n, g) :
        Source.read_levels(Source.level_path(p.source, n, g), q.coupling, n, g)
    end)
    return data
end

"""
    anchor(data, κ, time)

Bounds on the twisted traces at `time` for the stored rings, the caps of the three sectors and
the sector masses at the longest stored ring. Every cap is rechecked exactly.
"""
function anchor(data, κ::Q, time::Q)
    traces = Dict(d.n => trace_bounds(d, time, κ) for d in data)
    table = Source.sector_table(traces)
    filters = propose_filters(table)
    for (s, f) in enumerate(filters)
        poly = filter_poly(f.a, f.q)
        bound = pairing_upper(poly, Dict(n => t[s] for (n, t) in table))
        cap_valid(poly, f.v, bound) || error("the cap of sector $s fails")
    end
    q = maximum(keys(table))
    return (; κ, time, q, traces, caps = map(f -> f.v, filters), masses = last.(table[q]))
end

"""
    shifted_trace(a, n)

Upper bound on e^{−κ n t} Z_n(t) at the time of the anchor `a`: the trace bound of the table for
n ≤ q, and for longer even rings the sector masses at q concentrated at the caps (the allowed
weights are majorized by ⌊M/v^q⌋ copies of v^q and one remainder, and the power n/q is convex).
"""
function shifted_trace(a, n)
    iseven(n) && n >= 4 || error("unexpected ring length")
    n <= a.q && return ball(a.traces[n][1][2])
    z = ball(0)
    for i in eachindex(MULTIPLICITY)
        v, mass = a.caps[i]^a.q, a.masses[i]
        v > 0 && mass >= 0 || error("invalid capped mass")
        count, rest = fldmod(mass, v)
        term = ball(count) * ball(a.caps[i])^n
        iszero(rest) || (term += exp(ball(n // a.q) * log(ball(rest))))
        z += MULTIPLICITY[i] * term
    end
    return z
end

"Upper bounds on F(n, base) − 1 for the grid lengths, in the normalization with the shift s."
function base_row(a, p::Setup, lengths)
    a.time == p.base || error("the anchor is at another inverse temperature")
    return map(lengths) do n
        factor = exp(ball(-p.base * (p.shift - a.κ) * n))
        sup(factor * shifted_trace(a, n) - 1)
    end
end

# ------------------------------------------------------------------ trial state
"The transfer matrix E, the bond insertion E_h and the powers E^k, k ∈ {1, 2, 4, 8, long}."
struct Trial
    Eh::Ball
    pows::Dict{Int,Ball}
    c::Source.TwistedRings.Couplings
end

"Balls for the matrices of the trial tensor `A`; the bounds are those of `TrialEnergy`."
function prepare_trial(A::Array{Float64,3}, c, long::Int)
    ispow2(long) && long > PAD || error("the long power must be a power of two")
    χ, d = size(A, 1), size(A, 2)
    d^2 == size(c.h, 1) || error("the tensor does not fit the cell")
    site = [A[:, s, :] for s in 1:d]
    E = kron_sum(site, site)
    pairs = [site[s] * site[t] for s in 1:d for t in 1:d]
    a = sum(x -> _fnorm(x)^2, site)
    δ = _gamma(χ + 2) * a + d^2 * χ^3 * TINY
    weighted = [sum(c.h[i, j] * pairs[j] for j in 1:d^2) for i in 1:d^2]
    K = kron_sum(pairs, weighted)
    P = a + δ
    extra = c.absnorm * (2P * δ + δ^2) + _gamma(d^2 + 2) * c.absnorm * P^2 + d^4 * χ^4 * TINY
    pows = Dict(1 => E)
    X, k = E, 1
    while k < long
        X, k = X * X, 2k
        (k <= PAD || k == long) && (pows[k] = X)
    end
    return Trial(Ball(K.center, K.radius + extra), pows, c)
end

"""
    centered_trace(t, p) -> (lo, hi)

Enclosure of Tr(E^8 (E_h + s E²) E^8 E^long), the expectation of one bond term plus s in the
unnormalized trial state on the end ring. The insertion is centered before the long power is
contracted, so that the error of the long power multiplies a small matrix.
"""
function centered_trace(t::Trial, p::Setup)
    t.c.bond_error == 0 || error("expected an exact bond matrix")
    h, e = t.Eh, t.pows[2]
    k = Float64(p.shift)
    abs(Q(k) - p.shift) <= _gamma(1) * p.shift || error("inexact shift conversion")
    c = h.center + k * e.center
    scale = _fnorm(h.center) + p.shift * _fnorm(e.center)
    r = h.radius + p.shift * e.radius + _gamma(4) * scale + 10length(c) * TINY
    side = t.pows[PAD]
    return trace_product(side * (Ball(c, r) * side), t.pows[p.long])
end

"Upper bound on the ground energy of the ring of L rungs, 6 ≤ L ≤ 4 PAD, from the trial state."
function ring_energy(t::Trial, L::Int)
    iseven(L) && 6 <= L <= 4PAD || error("unexpected ring length")
    k = L ÷ 2 - 1
    half = reduce(*, [t.pows[1<<b] for b in 3:-1:0 if isodd(k >> b)])
    whole = half * t.pows[1]
    norm_lo, norm_hi = trace_product(whole, whole)
    norm_lo > 0 || error("the norm of the trial state is not certified positive")
    _, energy_hi = trace_product(t.Eh, half * half)
    energy_hi < 0 || error("the trial energy is not certified negative")
    return L * (energy_hi / norm_hi + t.c.bond_error)
end

function read_trial(p::Setup)
    A = Source.read_trial(p.source)
    return prepare_trial(A, Source.couplings(source(p).coupling), p.long)
end

"The trial state on the end ring is nonzero and has energy below −N s."
function verify_end_ring(t::Trial, p::Setup)
    lo, hi = centered_trace(t, p)
    hi < 0 || error("the comparison of the ground energy of the end ring fails")
    println("  centered trace at L = $(end_ring(p)) in [", Float64(lo), ", ", Float64(hi), "]")
    return true
end

# ------------------------------------------------------------------ momentum trials
"""
    trial_data(id, p, g; dir = RESULTS)

For the grid lengths n of the band range and 1 ≤ l ≤ ⌈n/per⌉: upper bounds u on the Rayleigh
quotient of H_n + n s at the momentum π + 2πl/n in the sector of magnetization one, and the
enclosures `weights[i, j]` of 6 Σ_l e^{−t_j u}. The numbers u are used as exact binary numbers.
"""
function trial_data(id, p::Setup, g::Grid; dir = RESULTS)
    weights = fill(ball(0), length(g.lengths), length(g.times))
    energies = Dict{Int,Vector{BigFloat}}()
    ns = filter(n -> p.band[1] <= n <= p.band[2], g.lengths)
    isempty(ns) && return (; weights, energies)
    c = Source.couplings(source(p).coupling)
    c.bond_error == 0 || error("expected an exact bond matrix")
    trial = Momenta.read_trial(magnon_path(id; dir), c.cell.charge)
    t = Momenta.correlations(trial, c.h, p.shift, ns)
    for (i, n) in enumerate(g.lengths)
        n in ns || continue
        cld(n, p.per) < n ÷ 2 || error("too many momenta at length $n")
        energies[n] = [sup(Momenta.rayleigh(t, n, l)) for l in 1:cld(n, p.per)]
        for (j, b) in enumerate(g.times)
            weights[i, j] = 6 * sum(exp(-ball(b) * ball(e)) for e in energies[n])
        end
    end
    return (; weights, energies)
end

# ------------------------------------------------------------------ rings below the grid
"Upper bound on the lowest eigenvalue from the listed levels of the untwisted ring."
lowest_upper(r::RingData) = minimum(Q(x) + l.radius for l in r.levels[1] for x in l.center)

"""
    short_rings(data, t, p)

The gap exceeds the claim on the even rings of 4 to `start − 2` rungs. For the complete spectra
(4, 6, 8 rungs) one eigenvalue lies below the lowest upper endpoint plus the claim. For the
other rings, with an upper bound e on the ground energy (the lowest enclosed level for 10 and 12
rungs, the trial state beyond) and some inverse temperature u of `bridge`,
1 + 3 e^{−u Δ} ≤ e^{u E_L} Z_L(u) ≤ e^{u (e + κ L)} U_L(u) < 1 + 3 e^{−u claim}.
"""
function short_rings(data, t::Trial, p::Setup)
    κ = source(p).κ
    d = size(t.c.h, 1)                       # states of two cells
    anchors = [anchor(data, κ, u) for u in p.bridge]
    for r in data
        r.n >= p.start && error("the grid must start beyond the stored rings")
        if complete(r)
            levels = r.levels[1]
            sum(l.multiplicity * length(l.center) for l in levels) == isqrt(d)^r.n ||
                error("incomplete spectrum at $(r.n) rungs")
            first = lowest_upper(r)
            low = sum(l.multiplicity * count(x -> Q(x) - l.radius <= first + p.claim, l.center)
                for l in levels)
            low == 1 || error("the complete spectrum of $(r.n) rungs fails")
        end
    end
    stored = Dict(r.n => r for r in data)
    # The loop below starts at 10 rungs: the shorter rings must be among the complete spectra.
    all(n -> haskey(stored, n) && complete(stored[n]), 4:2:8) ||
        error("the rings of 4, 6, 8 rungs must be stored with complete spectra")
    worst = zero(BigFloat)
    for n in 10:2:p.start-2
        haskey(stored, n) && complete(stored[n]) && continue
        e = haskey(stored, n) ? lowest_upper(stored[n]) : ring_energy(t, n)
        ratio = minimum(anchors) do a
            residual = exp(ball(a.time * (e + n * κ))) * shifted_trace(a, n) - 1
            sup(residual * exp(ball(a.time * p.claim)) / 3)
        end
        ratio < 1 || error("the short ring of $n rungs fails with ratio $(Float64(ratio))")
        worst = max(worst, ratio)
    end
    println("  rings below the grid: test ratio at most ", Float64(worst))
    return true
end

# ------------------------------------------------------------------ grid and seed
function verify_grid(g::Grid, base, band, x, y, p::Setup)
    _, steps = Comparison.propose_steps(g, Float64.(base), Float64.(mid.(band)), Float64.(x),
        Float64.(y))
    a = Comparison.verify(g, base, band, x, y, steps)
    excess = Comparison.seed_excess(g, a)
    for s in 1:2
        sup(2 * ball(excess[s])) <= p.defects[s] ||
            error("insufficient purity at length $(s * p.seed)")
        println("  trace excess at L = $(s * p.seed), beta = $(p.beta) at most ",
            Float64(excess[s]))
    end
    Comparison.interpolate(g, a, p.claim)
    return a
end

function chain_bound(p::Setup)
    bound = certified_gap_bound(p.defects..., Q(p.beta)).bound
    !isnothing(bound) && Q(bound) >= p.claim || error("the interval bound fails")
    chain = rational_gap_chain(p.defects..., p.seed, Q(p.beta); steps = 2, grid = big(10)^1100)
    q = parse_rational(chain["gap_strict_lower"])
    q > p.claim || error("the rational chain fails")
    println("  interval bound $bound, rational chain > $(Float64(q))")
    return q
end

# Every field except the two lists of rates is rebuilt by the checker; the rates are witnesses.
function fields(id, p::Setup, x, y, chain)
    q, g = source(p), grid(p)
    names = [basename(Source.level_path(p.source, n, k))
             for n in (Source.STORED_FULL..., Source.partial_rings(q)...) for k in 1:3]
    push!(names, basename(Source.trial_path(p.source)))
    hashes = Dict(f => sha256_file(joinpath(Source.RESULTS, f)) for f in names)
    isempty(filter(n -> p.band[1] <= n <= p.band[2], g.lengths)) ||
        (hashes[basename(magnon_path(id))] = sha256_file(magnon_path(id)))
    return Dict{String,Any}(
        "format" => "CertifiedGaps ring gap certificate v1 (pressure comparison)",
        "model" => Dict("name" => "two-leg spin-1/2 Heisenberg ladder",
            "hamiltonian" => "H_L = sum_j sum_a S_{a,j}.S_{a,j+1} + Jperp sum_j S_{1,j}.S_{2,j}",
            "cell" => "one rung (two spins); lengths count rungs",
            "Jperp" => string(q.coupling)),
        "params" => Dict("Jperp" => string(q.coupling)),
        "rp" => "-h = sum_C C x F C F, C in {X,A,Z}x1, 1x{X,A,Z}, F = sigma_y x sigma_y, " *
            "o = U (Jperp S1.S2) U^T, U = 1 x exp(i pi S^y)",
        "lengths" => Dict("L0" => "4", "parity" => "even", "boundary" => "periodic"),
        "seed" => Dict("n0" => string(p.seed), "beta0" => string(p.beta),
            "eps_s" => string(p.defects[1]), "eps_t" => string(p.defects[2])),
        "gap_lower_bound" => string(p.claim),
        "interval_bound_decimal" => string(Float64(p.claim)),
        "chain" => Dict("steps" => "2", "grid" => string(big(10)^1100),
            "gap_strict_lower" => string(chain)),
        "end_ring" => Dict("length" => string(end_ring(p)), "shift" => string(p.shift)),
        "trace_shift" => string(q.κ), "base_beta" => string(p.base),
        "bridge_betas" => string.(p.bridge), "grid_start" => string(p.start),
        "length_grid" => string.(g.lengths), "beta_grid" => string.(g.times),
        "thermal_rates" => string.(x), "spatial_rates" => string.(y),
        "source_point" => p.source,
        "momentum_trials" => Dict("first_length" => string(p.band[1]),
            "last_length" => string(p.band[2]), "per" => string(p.per)),
        "input_sha256" => hashes)
end

const SOURCES = ("src", "scripts")

"""
    certify(id; dir = RESULTS)

Search the two lists of rates for `POINTS[id]`, verify every step, and write the certificate.
"""
function certify(id; dir = RESULTS)
    p = POINTS[id]
    println("$id:"); flush(stdout)
    data, g = inputs(p), grid(p)
    base = base_row(anchor(data, source(p).κ, p.base), p, g.lengths)
    band = trial_data(id, p, g; dir).weights
    x, y = Comparison.search(g, Float64.(base), Float64.(mid.(band)))
    verify_grid(g, base, band, x, y, p)
    GC.gc()                                  # the transfer matrices of the end ring are large
    trial = read_trial(p)
    verify_end_ring(trial, p)
    short_rings(data, trial, p)
    cert = fields(id, p, x, y, chain_bound(p))
    cert["metadata"] = model_metadata(MODEL, "point $id"; dirs = SOURCES,
        packages = (IntervalArithmetic, KrylovKit), certified = true)
    write_result(certificate_path(id; dir), cert)
    println("  wrote $(certificate_path(id; dir))")
    return cert
end

"""
    check(id; full = false, dir = RESULTS)

Verify the certificate of `POINTS[id]`: hashes, reflection positivity, the trial state on the end
ring, the trace bounds from the stored levels (with `full`, from levels computed afresh), every
step of the comparison with the stored rates, the rings below the grid, and the doubling chain.
"""
function check(id; full = false, dir = RESULTS)
    p = POINTS[id]
    println("$id:"); flush(stdout)
    d = read_exact_json(certificate_path(id; dir))
    files = verify_model_metadata(pop!(d, "metadata"), MODEL; dirs = SOURCES)
    x = parse_rational.(d["thermal_rates"])
    y = parse_rational.(d["spatial_rates"])
    d == fields(id, p, x, y, chain_bound(p)) ||
        error("the certificate fields or the input hashes differ")
    data, g = inputs(p; full), grid(p)
    base = base_row(anchor(data, source(p).κ, p.base), p, g.lengths)
    verify_grid(g, base, trial_data(id, p, g; dir).weights, x, y, p)
    GC.gc()                                  # the transfer matrices of the end ring are large
    trial = read_trial(p)
    verify_end_ring(trial, p)
    short_rings(data, trial, p)
    println("$id: ok ($files sources); gap >= $(p.claim) = $(Float64(p.claim)) for every even ",
        "L >= 4", full ? ", spectra recomputed" : "")
    return true
end

end
