"""Thermal data at the two intermediate lengths of the projected comparison."""
module Middle

using ..Pilot: parse_rational, Scalar, ThermalSearch, TwistSearch, Twists, Bulk, PaperVTrials
using ..Pilot: charged_trial, singlet_bounds, FiniteSpectra, read_result, write_result
using ..Pilot: study_metadata, verify_model_metadata, ROOT, DIRS, FILES
using ..Pilot.TwistSearch: MIDPAIRS

const FORMAT = "spin-2 intermediate trials v1"
const LENGTHS = (54, 80)
const MULT = [3, 5, 6, 5, 3, 1]

function quintet(n)
    H = ThermalSearch
    s, A, rho = H.initial([1, 2, 2, 1])
    U = H.optimize(s, A, rho, n, 40, 6)
    return H.charged(s, n, 0, U, rho, 30)
end

"""Propose the filtered singlet, the two quintets and the four twisted links."""
function proposal()
    return Any[ThermalSearch.medium(), quintet.(LENGTHS)...,
               TwistSearch.proposal(MIDPAIRS; tau = 0.775)]
end

function parameters(t)
    @assert length(t) == 4 && length(t[1]) == 4
    n, order, mult, coeff = t[1]
    @assert n == "54" && order == "6" && parse.(Int, mult) == MULT
    X = PaperVTrials.trial(MULT, parse.(Int, coeff))
    q = [charged_trial(s, 0, x) for (s, x) in zip(LENGTHS, t[2:3])]
    site, links... = Twists.parameters(t[4])
    return (; X, q, site, links)
end

function measure(t)
    (; X, q, site, links) = parameters(t)
    s = singlet_bounds(54, MULT, X; order = 6)
    println("Filtered singlet at 54 sites ", Float64.(s))
    flush(stdout)
    c = [last(FiniteSpectra.trial_interval(g))+n*Scalar.SHIFT for (g, n) in zip(q, LENGTHS)]
    println("Quintet trial ceilings ", Float64.(c))
    flush(stdout)
    e = map(eachindex(MIDPAIRS)) do i
        GC.gc()
        Twists.charged(site, links[i], MIDPAIRS[i]...)
    end
    return [s..., c[1], e[1], e[2], c[2], e[3], e[4]]
end

config() = Dict("lengths" => string.(collect(LENGTHS)), "shift" => string(Scalar.SHIFT))

"""Compute the intermediate energy and variance enclosures and save their trial data."""
function record(path, t)
    b = measure(t)
    bounds = [Scalar.down(b[1], 10^7); Scalar.up.(b[2:end], 10^7)]
    data = Dict("format" => FORMAT, "metadata" => study_metadata(config()),
                "payload_sha256" => Bulk.fingerprint((t, string.(bounds))),
                "trial" => t, "bounds" => string.(bounds))
    write_result(path, data)
    return bounds
end

"""Check both thermal rows using the periodic singlet enclosure at 80 sites."""
function check(path, singlet80; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == FORMAT && meta["certified"] === false
    @assert meta["config"] == config()
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    t = data["trial"]
    parameters(t)
    @assert data["payload_sha256"] == Bulk.fingerprint((t, data["bounds"]))
    bounds = parse_rational.(data["bounds"])
    @assert length(bounds) == 9
    if full
        b = measure(t)
        @assert bounds[1] <= b[1] && all(b[2:end] .<= bounds[2:end])
    end
    return bounds[1:6], [singlet80; bounds[7:9]]
end

end
