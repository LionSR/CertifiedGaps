# Refreshes only the provenance metadata of the stored complete-spectrum certificates
# (`POINTS`, results/certificate_d<d>.json)
# after an edit of model-local sources, without changing any certified number
# (`GapCertificates.refresh_point`).
#
#     julia --project=code/julia code/models/spin1_dimerized/scripts/refresh_metadata.jl [d ...]
include(joinpath(@__DIR__, "..", "src", "DimerizedCertificate.jl"))
using .DimerizedCertificate
using CertifiedGaps.GapCertificates: refresh_point
const D = DimerizedCertificate

for δ in (isempty(ARGS) ? sort(collect(keys(D.POINTS))) : [parse(Int, a) // 10 for a in ARGS])
    path = D.certificate_path(δ)
    model, kw = D.point(δ)
    cert = refresh_point(path, model; kw..., record = ["frame"])
    println(basename(path), ": metadata refreshed; every other value is unchanged; gap > ",
        cert["gap_lower_bound_decimal"])
end
