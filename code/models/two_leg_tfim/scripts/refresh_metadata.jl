# Refreshes only the provenance metadata of the stored complete-spectrum certificates
# (`Ladder.POINTS`, results/certificate_g<g>.json)
# after an edit of model-local sources, without changing any certified number
# (`GapCertificates.refresh_point`).
#
#     julia --project=code/julia code/models/two_leg_tfim/scripts/refresh_metadata.jl [g]
include(joinpath(@__DIR__, "..", "src", "Ladder.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .Ladder, .RitzSeeds
using CertifiedGaps.GapCertificates: refresh_point
const ROOT = dirname(@__DIR__)

points = isempty(ARGS) ? POINTS : filter(p -> p.g == parse(Rational{Int}, only(ARGS)), POINTS)
isempty(points) && error("no complete-spectrum point selected; see Ladder.POINTS")
for p in points
    path, model = point_path(ROOT, p.g), ladder(p.g)
    cert = refresh_point(path, model; p.n0, p.β0, params = (; p.g), model_dir = ROOT,
        sources = SOURCES, rp = ladder_rp(model))
    println(basename(path), ": metadata refreshed; every other value is unchanged; gap > ",
        cert["gap_lower_bound_decimal"])
end
