# Refreshes only the provenance metadata of the stored complete-spectrum n₀ = 8 certificates
# (`SEEDS`, results/certificate_<h>.json)
# after an edit of model-local sources, without changing any certified number
# (`GapCertificates.refresh_point`).
#
#     julia --project=code/julia code/models/heisenberg_staggered_field/scripts/refresh_metadata.jl [h ...]
include(joinpath(@__DIR__, "..", "src", "common.jl"))
using CertifiedGaps.GapCertificates: refresh_point

for h in (isempty(ARGS) ? FIELDS : parse_rational.(ARGS))
    path = certificate_path(h)
    cert = refresh_point(path, site_model(h); point(h)...)
    println(basename(path), ": metadata refreshed; every other value is unchanged; gap > ",
        cert["gap_lower_bound_decimal"])
end
