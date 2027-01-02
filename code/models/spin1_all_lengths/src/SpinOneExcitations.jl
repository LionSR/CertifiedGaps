"""Spin-1 Heisenberg certificate by pressure comparison with momentum trials."""
module SpinOneExcitations

using CertifiedGaps: certified_gap_bound
using CertifiedGaps.ExactArithmetic: RationalBig as Q, parse_rational
using CertifiedGaps.Recurrence: rational_gap_chain
using CertifiedGaps.Results
using CertifiedGaps.VerifiedSpectra: _gamma, _fnorm, TINY
using IntervalArithmetic, KrylovKit

const MODEL = dirname(@__DIR__)
const CERTIFICATE = joinpath(MODEL, "results", "certificate.json")
const POINT = "theta_0"
const CLAIM = Q(7, 20)
const LONG = 16384
const PAD = 8
const ODD_START = 97
const ROTATED_START = 328
const SHIFT_ERROR = Q(1, 50000)

include(joinpath(MODEL, "..", "blbq_all_even", "src", "BLBQAllEven.jl"))
using .BLBQAllEven: prepare_trial, energy_upper_fast, short_ring_gap
using .BLBQAllEven.BLBQLiftedSeed
using .BLBQLiftedSeed: Couplings, read_trial, propose_filters, sector_table
using .BLBQLiftedSeed.TrialEnergy: Ball, trace_product
using .BLBQLiftedSeed.TraceTable: MULTIPLICITY, RingData, set_tail!, trace_bounds,
    filter_poly, pairing_upper, cap_valid

include("Sixteen.jl")
include("OddMoments.jl")
include("Momenta.jl")
include("Comparison.jl")
include("Interpolation.jl")
using .Comparison: ball, BASE, SHIFT, N, SEED, BETA, LENGTHS, TIMES, DEFECTS, START

# Rebuild the shorter trace bounds, including the missing mass at each length.
# The pressure calculation needs no gap or seed from the earlier certificate.
function inputs(; full = false)
    b = BLBQLiftedSeed
    p = b.POINTS[POINT]
    p.angle == 0 && p.q == 14 || error("unexpected source point")
    b.verify_rp(p.angle)
    data, _ = b.rings(p, n -> ntuple(3) do g
        full ? b.compute_levels(p.angle, n, g) :
            b.read_levels(b.level_path(POINT, n, g), p.angle, n, g)
    end)
    extra = RingData(16, full ? Sixteen.spectra() : Sixteen.read_levels())
    set_tail!(extra, data, Q(6), p.κ)
    push!(data, extra)
    return data
end

function anchor(data, time)
    p = BLBQLiftedSeed.POINTS[POINT]
    traces = Dict(d.n => trace_bounds(d, time, p.κ) for d in data)
    table = sector_table(traces)
    caps = map(x -> x.v, propose_filters(table))
    if time == BASE || time == OddMoments.SHORT_TIME
        # An even polynomial optimized near the leading eigenvalue. Check its
        # exact inequality, independent of how the coefficients were selected.
        if time == BASE
            q = Q[-787334, 0, 67206027, 0, -559284808, 0, 10^9] ./ 10^9
            v = Q(10002506, 10^7)
        else
            q = Q[-1250243, 0, 72080775, 0, -558687595, 0, 10^9] ./ 10^9
            v = Q(1001763, 10^6)
        end
        poly = filter_poly(2, q)
        bound = pairing_upper(poly, Dict(n => s[1] for (n, s) in table))
        cap_valid(poly, v, bound) || error("leading sector cap fails")
        caps = (v, caps[2], caps[3])
    end
    masses = last.(table[16])
    return (; p, time, traces, caps, masses)
end

# Reuse the short MPS transfer powers on both sides of the centered insertion.
# The same long power occurs in numerator and denominator. Centering first avoids
# paying its uncertainty twice at the scale of the full energy.
function centered_trace(trial)
    trial.c.bond_error == 0 || error("expected the exact spin-1 exchange matrix")
    LONG + 2PAD + 2 == N && ispow2(LONG) && ispow2(PAD) || error("bad trial length")
    h, e = trial.Eh, trial.pows[2]
    k = Float64(SHIFT)
    abs(Q(k) - SHIFT) <= _gamma(1) * SHIFT || error("inexact shift conversion")
    c = h.center + k * e.center
    scale = _fnorm(h.center) + SHIFT * _fnorm(e.center)
    r = h.radius + SHIFT * e.radius + _gamma(4) * scale + 10length(c) * TINY
    side = trial.pows[1 + trailing_zeros(PAD)]
    v = side * (Ball(c, r) * side)
    return trace_product(v, trial.pows[1 + trailing_zeros(LONG)])
end

# In each sector concentrate the allowed mass at its cap, then take the
# n/16-th powers of the resulting list, including any fractional part.
function shifted_trace(data, n)
    iseven(n) && n >= 10 || error("unexpected ring length")
    n <= 16 && return ball(data.traces[n][1][2])
    z = ball(0)
    for i in eachindex(MULTIPLICITY)
        v, mass = data.caps[i]^16, data.masses[i]
        v > 0 && mass >= 0 || error("invalid capped mass")
        count, rest = fldmod(mass, v)
        term = ball(count) * ball(data.caps[i])^n
        iszero(rest) || (term += exp(ball(n // 16) * log(ball(rest))))
        z += MULTIPLICITY[i] * term
    end
    return z
end

function base_row(data)
    return map(LENGTHS) do n
        factor = exp(ball(-BASE * (SHIFT - data.p.κ) * n))
        sup(factor * shifted_trace(data, n) - 1)
    end
end

# Recompute the ground-energy comparisons instead of trusting energies printed by a scan.
function verify_trials(data)
    c = Couplings(data.p.angle)
    for n in 2:2:8
        short_ring_gap(c, n).gap_lo > CLAIM || error("short spectrum fails at $n")
    end
    trial = prepare_trial(read_trial(POINT), c; max_exp = LONG)
    lo, hi = centered_trace(trial)
    hi < 0 || error("end-ring ground-energy comparison failed")
    println("centered trace at L=$N in [", Float64(lo), ", ", Float64(hi), "] (approx.)")
    for n in 10:2:START-2
        e = energy_upper_fast(trial, n)
        residual = exp(ball(data.time * (e + n * data.p.κ))) * shifted_trace(data, n) - 1
        sup(residual * exp(ball(data.time * CLAIM))) < 3 || error("short bridge fails at $n")
    end
    return true
end

# The unknown common shift is handled in the direct power-sum inequality.
# Work with trial energies relative to -n*SHIFT, a fixed exact reference.
function trial_data()
    even = filter(n -> 60 <= n <= 224, LENGTHS)
    ns = sort(union(even, 11:2:ROTATED_START-1))
    ground = Dict(n => (Ref(ball(0)), Ref(ball(0))) for n in 11:2:ODD_START-2)
    t = Momenta.correlations(Momenta.read_trial(), SHIFT, ns; ground)
    energies = Dict(n => [sup(Momenta.rayleigh(t, n, l)) for l in 1:cld(n, 20)]
        for n in ns)
    weights = fill(ball(0), length(LENGTHS), length(TIMES))
    for (i, n) in enumerate(LENGTHS)
        n in even || continue
        for (j, b) in enumerate(TIMES)
            weights[i, j] = 6 * sum(exp(-ball(b) * ball(e)) for e in energies[n])
        end
    end
    return (; weights, ground, energies)
end

function verify_grid(base, band, x, y)
    _, steps = Comparison.propose_steps(Float64.(base), Float64.(mid.(band)),
        Float64.(x), Float64.(y))
    a = Comparison.verify(base, band, x, y, steps)
    Comparison.verify_seed(a, CLAIM)
    for n in (SEED, 2SEED)
        i, j = only(findall(==(n), LENGTHS)), only(findall(==(BETA), TIMES))
        println("trace excess upper bound at L=$n, beta=$BETA ≈ ", Float64(a[i, j]))
    end
    return a
end

function short_odd(even, trials; full = false)
    time = OddMoments.SHORT_TIME
    info = anchor(even, time)
    shift = info.p.κ
    data = OddMoments.rings(even, shift; full)
    traces = Dict(d.n => trace_bounds(d, time, shift) for d in data)
    table = sector_table(traces)
    worst = zero(BigFloat)
    for n in 3:2:ODD_START-2
        if n <= 9
            # Use the complete untwisted spectrum already computed for the traces.
            levels = only(d for d in data if d.n == n).levels[1]
            sum(l.multiplicity * length(l.center) for l in levels) == 3^n ||
                error("incomplete spectrum")
            first = minimum(Q(x) + l.radius for l in levels for x in l.center)
            count_low = sum(l.multiplicity * count(x -> Q(x) - l.radius <= first + CLAIM,
                l.center) for l in levels)
            count_low == 1 || error("short odd spectrum fails at $n")
            continue
        end
        mass = n <= 13 ? traces[n][1][2] : OddMoments.signed_trace(table, info.caps, n)
        excess = ball(mass) * exp(ball((shift - SHIFT) * time * n)) - 1
        w, e = trials.ground[n]
        inf(w[]) > 0 || error("trial norm not positive")
        deficit = -expm1(-ball(time) * (e[] / w[]))
        ratio = Interpolation.gap_test(excess, deficit, ball(time), CLAIM, trials.energies[n])
        ratio < 1 || error("short odd test fails at $n with ratio $ratio")
        worst = max(worst, ratio)
    end
    println("odd short-ring test ratio at most ", Float64(worst), " (approx.)")
    return true
end

function interpolate(a, base, trials)
    # A single end-ring estimate controls the normalization of every trial.
    sup(log1p(ball(base[end]))) <= inf(ball(SHIFT_ERROR * BASE * N)) ||
        error("shift uncertainty too large")
    approx = Float64.(a)
    worst = maximum(ODD_START:2:ROTATED_START-1) do n
        upper = [sup(ball(e) + ball(n * SHIFT_ERROR)) for e in trials.energies[n]]
        Interpolation.check_range(a, approx, n, n, CLAIM, upper)
    end
    println("odd grid test ratio at most ", Float64(worst), " (approx.)")
    first = only(findall(==(ROTATED_START), LENGTHS))
    last = only(findall(==(SEED), LENGTHS))
    worst = maximum(first:last-1) do i
        Interpolation.check_range(a, approx, LENGTHS[i], LENGTHS[i+1], CLAIM)
    end
    println("uniform rotation test ratio at most ", Float64(worst), " (approx.)")
    return Interpolation.check_tail(CLAIM)
end

function chain_bound()
    bound = certified_gap_bound(DEFECTS..., Q(BETA)).bound
    !isnothing(bound) && Q(bound) >= CLAIM || error("interval bound fails")
    chain = rational_gap_chain(DEFECTS..., SEED, Q(BETA); steps = 2, grid = big(10)^1100)
    q = parse_rational(chain["gap_strict_lower"])
    q > CLAIM || error("rational chain fails")
    println("interval bound $bound, rational chain > $q")
    return q
end

# Pin every stored input used in a fast check. The rate vectors are witnesses
# verified by inequalities. Reconstruct the remaining fields independently.
function fields(x, y, q)
    files = [BLBQLiftedSeed.trial_path(POINT), Sixteen.PATH, Momenta.PATH, OddMoments.PATH]
    append!(files, [BLBQLiftedSeed.level_path(POINT, n, g) for n in (10, 12, 14) for g in 1:3])
    return Dict{String,Any}(
        "format" => "CertifiedGaps ring gap certificate v1 (momentum trials)",
        "model" => "periodic spin-1 Heisenberg chain, one site per cell",
        "params" => Dict("J" => "1"),
        "rp" => "G = i S in the Cartesian basis, -h = sum G tensor G, o = 0",
        "lengths" => Dict("L0" => "2", "parity" => "all", "boundary" => "periodic"),
        "odd" => Dict("direct_beta" => string(OddMoments.SHORT_TIME),
            "grid_start" => string(ODD_START), "shift_error" => string(SHIFT_ERROR)),
        "rotation" => Dict("group" => "SO(3)", "L0" => string(ROTATED_START)),
        "seed" => Dict("n0" => string(SEED), "beta0" => string(BETA),
            "eps_s" => string(DEFECTS[1]), "eps_t" => string(DEFECTS[2])),
        "gap_lower_bound" => string(CLAIM),
        "interval_bound_decimal" => "0.35",
        "chain" => Dict("steps" => "2", "grid" => string(big(10)^1100),
            "gap_strict_lower" => string(q)),
        "end_ring" => Dict("length" => string(N), "shift" => string(SHIFT)),
        "length_grid" => string.(LENGTHS), "beta_grid" => string.(TIMES),
        "thermal_rates" => string.(x), "spatial_rates" => string.(y),
        "input_sha256" => Dict(basename(f) => sha256_file(f) for f in files))
end

const SOURCES = ("src", "scripts")

"Generate and verify pressure witnesses from the stored levels and two trial tensors."
function certify()
    data = inputs()
    verify_trials(anchor(data, Q(11)))
    base, trials = base_row(anchor(data, BASE)), trial_data()
    x, y = Comparison.search(Float64.(base), Float64.(mid.(trials.weights)))
    a = verify_grid(base, trials.weights, x, y)
    interpolate(a, base, trials)
    short_odd(data, trials)
    cert = fields(x, y, chain_bound())
    cert["metadata"] = model_metadata(MODEL, "spin-1 pressure comparison with momentum trials";
        dirs = SOURCES, packages = (IntervalArithmetic, KrylovKit), certified = true)
    write_result(CERTIFICATE, cert)
    println("wrote $CERTIFICATE")
end

"Verify the certificate, optionally recomputing the partial spectra through 16 sites."
function check(; full = false, path = CERTIFICATE)
    d = read_exact_json(path)
    verify_model_metadata(pop!(d, "metadata"), MODEL; dirs = SOURCES)
    x = parse_rational.(d["thermal_rates"])
    y = parse_rational.(d["spatial_rates"])
    d == fields(x, y, chain_bound()) || error("certificate fields or input hashes differ")
    data = inputs(; full)
    base, trials = base_row(anchor(data, BASE)), trial_data()
    a = verify_grid(base, trials.weights, x, y)
    interpolate(a, base, trials)
    short_odd(data, trials; full)
    verify_trials(anchor(data, Q(11)))
    println("periodic spin-1 Heisenberg gap >= $CLAIM for all L >= 2")
    println("same bound for every SO(3) seam rotation at all L >= $ROTATED_START")
    return true
end

end
