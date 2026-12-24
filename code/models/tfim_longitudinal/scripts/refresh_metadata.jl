# Refreshes only the provenance metadata of the 30 stored complete-spectrum n₀ = 6 certificates
# (`LongitudinalCertificate.points()`)
# after an edit of model-local sources, without changing any certified number
# (`GapCertificates.refresh_point`).
#
#     julia --project=code/julia code/models/tfim_longitudinal/scripts/refresh_metadata.jl
include(joinpath(@__DIR__, "..", "src", "LongitudinalCertificate.jl"))
using .LongitudinalCertificate
using CertifiedGaps.GapCertificates: refresh_point
const C = LongitudinalCertificate

for (g, h) in C.points()
    path, model = C.certificate_path(g, h), C.longitudinal(g, h)
    cert = refresh_point(path, model; n0 = C.N0, β0 = C.BETA0[(g, h)],
        params = Dict("g" => g, "h" => h), model_dir = C.ROOT, sources = C.SOURCES,
        rp = C.rp(model))
    println(basename(path), ": metadata refreshed; every other value is unchanged; gap > ",
        cert["gap_lower_bound_decimal"])
end
C.check_seed_table()
println("All 30 complete-spectrum certificates refreshed and seeds.json verified.")
