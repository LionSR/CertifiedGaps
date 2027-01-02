"""Rational comparisons for isolated spatial steps of the projected trace."""
module Pilot

using SHA, JSON3, IntervalArithmetic
using CertifiedGaps.ExactArithmetic: parse_rational, round_down, round_up, RationalBig
using CertifiedGaps.Results: read_result, write_result, model_metadata, verify_model_metadata
using CertifiedGaps.Results: source_hashes, sha256_file

include("Spatial.jl")
include(joinpath(Spatial.HalfChain.SPIN2, "scripts", "paper_v", "scalar", "Scalar.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const DIRS = ("src", "scripts")
const FILES = ("certify.jl", "check.jl")
const NAMES = ("spins", "q", "T", "X2", "W", "Wp")
const DELTA = big(1)//10^8
const SHIFT = Scalar.SHIFT
const FORMAT = "spin-2 auxiliary trial v2"
include("Coupled.jl")
include("Initial.jl")
include("Temporal.jl")
include("ThermalSearch.jl")

function parameters(t)
    b = parse(Int, t["beta"])
    n = parse(Int, t["multiplets"])
    steps = parse(Int, t["steps"])
    @assert b in (5, 7, 10, 15, 22) && 1 <= n <= 64 && steps >= 0
    s, q, T, X2, W, Wp = (Int[parse(Int, x) for x in t[k]] for k in NAMES)
    @assert length(s) == n == length(q) && all(j -> 0 <= j <= 8, s)
    @assert sum(2s .+ 1) <= 210
    @assert all(y -> -(128<<42) < y < (128<<42), q)
    for (l, x) in ((1, T), (2, X2), (1, W), (1, Wp))
        Spatial.R.tensors(s, l, x)
    end
    # For the last spatial step the singlet and insertion boundaries
    # have different virtual dimensions. The trials are independent.
    @assert (b == 22) == haskey(t, "extended")
    if b == 22
        @assert length(t["extended"]) == 3
        d, v, A = [parse.(Int, x) for x in t["extended"]]
        @assert 1 <= length(d) == length(v) <= 64
        Spatial.R.initialhalf((; spins = d, q = v, T = A, beta = b))
        extended = (d, v, A)
    else
        extended = (s, q, T)
    end
    return (; b, n, steps, s, q, T, probes = (X2, W, Wp), extended)
end

function fingerprint(t, row)
    p = parameters(t)
    a = (p.b, p.n, p.steps, p.s, p.q, p.T, p.probes..., collect(string.(row)))
    p.b == 22 && (a = (a, p.extended))
    return bytes2hex(sha256(JSON3.write(a)))
end

"""Recompute the spectral inputs, returning oriented intervals for the scalar step."""
function measure(t)
    p = parameters(t)
    y = if p.b >= 15
        Spatial.krylov_moments(p.extended..., p.b; depth = p.b == 15 ? 24 : 26)
    else
        Spatial.bounded_moments(p.s, p.q, p.T, p.b)
    end
    println("Auxiliary heat traces enclosed at beta = ", p.b)
    flush(stdout)
    x = Spatial.bounded_modes(p.s, p.q, p.T, p.b, p.probes)
    return (y.rayleigh, y.variance, x.quintet, -x.negative, x.positive)
end

function bounds(z)
    lo(x) = round_down(RationalBig(inf(x)), 10^8)-DELTA
    hi(x) = round_up(RationalBig(sup(x)), 10^8)+DELTA
    return (lo(z[1]), hi(z[1]), hi(z[2]), lo(z[3]), lo(z[4]), lo(z[5]))
end

function encloses(r, z)
    return r[1] <= inf(z[1]) && sup(z[1]) <= r[2] && sup(z[2]) <= r[3] &&
        all(r[i+1] <= inf(z[i]) for i in 3:5)
end

# Reuse Paper V's scalar arithmetic, with explicit replacement of the spatial
# inputs. The incoming trace ceiling is an assumption, even on a full replay.
function comparison(b, row; incoming = nothing, pieces = 8)
    lo, hi, v, r, s, w = row
    @assert 0 < lo <= hi && v >= 0 && min(r, s, w) > 0
    i = only(i for i in 2:length(Scalar.PATH) if
             Scalar.PATH[i-1][2] == b == Scalar.PATH[i][2])
    n, _, _, total = Scalar.PATH[i-1]
    isnothing(incoming) || (total = incoming)
    m, _, _, target = Scalar.PATH[i]
    a, h = Scalar.exponential((Spatial.EXACT_SHIFT-SHIFT)*b)
    groups = [(1, RationalBig(0))]
    for (d, x) in ((2, r), (6, s), (6, w))
        push!(groups, (d, Scalar.down((a*x)^n)))
    end
    l, u = Scalar.down(lo*a), Scalar.up(hi*h)
    room = total-Scalar.mass(groups)
    @assert 0 < l^n <= room < 2*l^n
    head(z) = ((u+z)^n, Scalar.up((u+z)^n))
    forced(z) = max(0, l-v/z)^n
    lift = coupled_lift(total, m//n, Scalar.down(l^n), groups, head, forced; pieces)
    return (; n, m, total, target, result = lift.separate, coupled = lift.coupled)
end

function study_metadata(config)
    meta = model_metadata(ROOT, config; dirs = DIRS, files = FILES,
                          packages = (JSON3, IntervalArithmetic))
    # Sibling sources and the starting tensor are provenance only. Replay
    # verifies the current arithmetic on the saved dyadic inputs.
    code = normpath(joinpath(ROOT, "..", ".."))
    base = joinpath("models", "spin2")
    meta["sibling_sha256"] = source_hashes(code;
        dirs = (joinpath(base, "scripts", "paper_v"),),
        files = (joinpath(base, "src", "Trials.jl"),))
    tensor = joinpath(base, "results", "trial-295-symmetric-certificate.json")
    meta["input_sha256"] = Dict(tensor => sha256_file(joinpath(code, tensor)))
    for k in ("julia_threads", "blas_threads")
        meta[k] = string(meta[k])
    end
    return meta
end

include("Bulk.jl")
include("BulkSearch.jl")
include("Long.jl")
include("TwistSearch.jl")
include("Twists.jl")
include("Middle.jl")

"""Save the dyadic proposal and outward rational bounds for an auxiliary step."""
function record(t, path)
    @assert isfile(joinpath(ROOT, "check.jl"))
    p = parameters(t)
    row = bounds(measure(t))
    step = comparison(p.b, row)
    config = Dict("beta" => string(p.b), "shift" => string(Spatial.EXACT_SHIFT))
    meta = study_metadata(config)
    data = Dict(
        "format" => FORMAT, "metadata" => meta, "trial" => t,
        "payload_sha256" => fingerprint(t, row), "bounds" => string.(row),
        "conditional_upper" => string(step.result),
        "coupled_upper" => string(step.coupled),
    )
    write_result(path, data)
    return step
end

"""Check a saved row and optionally recompute every auxiliary spectral bound."""
function check(path, beta; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == FORMAT && meta["certified"] === false
    @assert meta["config"]["shift"] == string(Spatial.EXACT_SHIFT)
    @assert parse(Int, meta["config"]["beta"]) == beta
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    t = data["trial"]
    row = parse_rational.(data["bounds"])
    @assert length(row) == 6
    @assert parameters(t).b == beta && data["payload_sha256"] == fingerprint(t, row)
    step = comparison(beta, row)
    @assert step.result == parse_rational(data["conditional_upper"])
    @assert step.coupled == parse_rational(data["coupled_upper"])
    if full
        encloses(row, measure(t)) || error("auxiliary spectral bound fails")
    end
    return step
end

end
