"""Link and spatial trials for the last three projected trace comparisons."""
module Twists

using ..Pilot: parse_rational, Scalar, Spatial, Bulk, TwistSearch, PaperVTrials, thermal
using ..Pilot: study_metadata, read_result, write_result, verify_model_metadata, ROOT, DIRS, FILES
using ..Pilot.TwistSearch: MULT, PAIRS
using IntervalArithmetic: interval, inf
using CertifiedGaps.Recurrence: to_interval
const P = PaperVTrials
const R = Spatial.R
const FORMAT = "spin-2 twisted trials v1"
const START = 793//big(500)

function parameters(t)
    @assert length(t) == 1+length(PAIRS)
    rows = [parse.(Int, v) for v in t]
    for (i, row) in enumerate(rows)
        @assert length(row) == last(P.regions(MULT, i == 1 ? 2 : 1))
        @assert all(z -> -(1<<50) < z < (1<<50), row)
    end
    return rows
end

function charged(site, link, n, k)
    L = P.links((; multiplicities = MULT, site, link))
    x, r = P.charge_energy(L, n, k, true)
    @assert r >= 0
    println("Length ", n, " harmonic ", k, " shifted upper bound ", Float64(x+r))
    flush(stdout)
    return x+r
end

function boundary(z)
    @assert length(z) == 4
    s, q, T, W = [parse.(Int, x) for x in z]
    @assert 1 <= length(s) == length(q) <= 64 && all(j -> 0 <= j <= 8, s)
    @assert sum(2s .+ 1) <= 210 && all(y -> -(128<<42) < y < (128<<42), q)
    return (; s, q, t = R.tensors(s, 1, T)), R.tensors(s, 1, W)
end

function negative(z)
    b, x = boundary(z)
    y, w = (Spatial.inserted(Spatial.checked_sectors(b, k), x, 32, 1, true) for k in 0:1)
    @assert inf(y.z) > 0
    shift = interval(w.c)-interval(y.c)-to_interval(Spatial.EXACT_SHIFT)
    return Scalar.Q(inf(-exp(32*shift)*w.z/y.z))
end

"""Propose the negative spatial mode at beta 32 using a beta-22 boundary."""
function probe()
    S = Spatial
    h = S.HalfChain.boundary()
    x = S.initial(S.HalfChain.truncate_boundary(h, 24))
    y = S.optimize(x, 22, 65)
    b = S.dyadic(y)
    a, d = (S.forms(S.eigenspaces(b, k), 32, 1) for k in 0:1)
    w = S.slack(a, d, 2, 32, -0.97015)
    grid(v) = string.(round.(Int, v .* 2.0^42))
    return [string.(y.s), string.(b.q), grid(y.x[25:end]), grid(w.x)]
end

function measure(t, z)
    site, links... = parameters(t)
    w = negative(z)
    println("Magnitude of the negative spatial quotient at least ", Float64(w))
    e = map(eachindex(PAIRS)) do i
        GC.gc()
        charged(site, links[i], PAIRS[i]...)
    end
    return [e; w]
end

# At beta 32 allocation of all remaining mass to a single spectral
# weight already suffices. No spatial singlet estimate is assumed.
function propagate(rows, bounds, incoming)
    @assert length(rows) == 3 && length(bounds) == length(PAIRS)+1
    @assert all(x -> x > 0, bounds)
    r = [rows[2]; bounds[1:2]]
    s = [rows[3]; bounds[3:4]]
    first = thermal(incoming, 22, 32, r; pieces = 32).coupled
    factor, _ = Scalar.exponential(32*(Spatial.EXACT_SHIFT-Scalar.SHIFT))
    groups = [(1, zero(Scalar.Q)), (6, Scalar.down((factor*bounds[5])^160))]
    second = Scalar.lift(first, 256//160, zero(Scalar.Q), zero(Scalar.Q), groups, Scalar.GRID)
    final = thermal(second, 32, 72, s; pieces = 32).coupled
    return (first, second, final)
end

function compare(rows, bounds)
    first, second, final = propagate(rows, bounds, START)
    @assert second <= Scalar.PATH[end-1][4] && final <= Scalar.PATH[end][4]
    return (first, second, final)
end

config() = Dict("dimension" => "137", "shift" => string(Scalar.SHIFT), "start" => string(START))

"""Check the four links and spatial insertion before writing the last three steps."""
function record(path, t, z, rows)
    b = measure(t, z)
    bounds = [Scalar.up.(b[1:4], 10^6); Scalar.down(b[5], 10^6)]
    result = compare(rows, bounds)
    data = Dict("format" => FORMAT, "metadata" => study_metadata(config()),
                "payload_sha256" => Bulk.fingerprint((t, z, string.(bounds))),
                "trial" => t, "probe" => z, "bounds" => string.(bounds),
                "conditional_upper" => string.(result))
    write_result(path, data)
    return result
end

"""Check the projected steps starting from the stated assumption at 160 sites."""
function check(path, rows; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == FORMAT && meta["certified"] === false
    @assert meta["config"] == config()
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    t, z = data["trial"], data["probe"]
    parameters(t)
    boundary(z)
    @assert data["payload_sha256"] == Bulk.fingerprint((t, z, data["bounds"]))
    bounds = parse_rational.(data["bounds"])
    result = compare(rows, bounds)
    @assert collect(string.(result)) == data["conditional_upper"]
    if full
        b = measure(t, z)
        @assert all(b[1:4] .<= bounds[1:4]) && b[5] >= bounds[5]
    end
    return result
end

end
