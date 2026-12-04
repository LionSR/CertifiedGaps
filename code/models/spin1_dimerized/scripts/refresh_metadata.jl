# Refreshes the provenance metadata of the stored complete-spectrum certificates (`POINTS`,
# results/certificate_d<d>.json) without changing any certified number.
#
#     julia --project=code/julia code/models/spin1_dimerized/scripts/refresh_metadata.jl [d]
#
# Why: the certificates pin the model-local sources (src/, certify.jl, check.jl) by SHA-256, so
# adding the coupled seed invalidates them, yet a fresh certify.jl run does not reproduce the
# stored numbers bit for bit (the verified radii of LAPACK eigenpairs vary from run to run), and
# the δ = 7/10 run needs a 6-cell spectrum with a 10 GB peak. The repository rule is that a
# certificate's numbers stay identical, so this script reuses the stored seed (εₛ, εₜ, the
# log Z enclosures and spectrum summaries of the original certify.jl run, which
# `check.jl --full` recomputes and compares) and re-derives everything else through the core:
# `certify_gap(...; seed)` re-verifies the exact RP identity and recomputes the model and RP
# records, the exact rational chain, the gap bound and the interval bound. It requires every
# value outside "metadata" to equal the stored one exactly (parsed with `parse_exact_json`, so
# integers and rationals compare as strings), and only then rewrites the metadata:
# `Results.model_metadata` with the default model-local sources, the original run
# configuration (`config`, including its run time) and, under `metadata_refresh`, the creation
# time and versions of the original run. Same approach as two_leg_tfim/scripts/refresh_metadata.jl.
include(joinpath(@__DIR__, "..", "src", "DimerizedCertificate.jl"))
using .DimerizedCertificate, CertifiedGaps, CertifiedGaps.GapCertificates
using CertifiedGaps.Results: read_result, write_result, model_metadata, parse_exact_json
using CertifiedGaps.ExactArithmetic: parse_rational
using JSON3
const D = DimerizedCertificate

# The JSON text of `data` as write_result stores it, parsed back exactly.
exact(data) = parse_exact_json(sprint(JSON3.pretty, data))
without_metadata(d) = Dict(k => v for (k, v) in d if k != "metadata")

deltas = isempty(ARGS) ? sort(collect(keys(D.POINTS))) : [parse(Int, a) // 10 for a in ARGS]
for δ in deltas
    path = D.certificate_path(δ)
    stored = read_result(path, Dict{String,Any})   # integers stay integers on rewrite
    s = stored["seed"]
    (haskey(s, "route") || haskey(stored, "blocking")) &&
        error("$(basename(path)): unexpected seed record")
    model, kw = D.point(δ)
    String(get(s, "positive_transfer", "")) == kw.positive_transfer ||
        error("$(basename(path)): unexpected positive_transfer reference")
    seed = (; n0 = kw.n0, β0 = parse_rational(s["beta0"]), blocking = nothing,
        kw.positive_transfer, eps_s = parse_rational(s["eps_s"]),
        eps_t = parse_rational(s["eps_t"]), log_partition = stored["log_partition"],
        spectra = stored["spectra"])
    cert = certify_gap(model; kw.n0, kw.β0, kw.params, kw.rp, kw.positive_transfer, seed)
    cert["frame"] = stored["frame"]
    exact(cert) == without_metadata(exact(stored)) ||
        error("$(basename(path)): the re-derived certificate differs from the stored one")
    old = stored["metadata"]
    metadata = model_metadata(D.ROOT, old["config"]; packages = (CertifiedGaps,),
        certified = true)
    metadata["metadata_refresh"] = Dict{String,Any}(
        "script" => "scripts/refresh_metadata.jl",
        "note" => "numbers of the original certify.jl run, unchanged; only the source and " *
                  "core hashes, versions and creation time were refreshed",
        "original_created_utc" => old["created_utc"],
        "original_julia" => old["julia"],
        "original_CertifiedGaps" => old["CertifiedGaps"])
    cert["metadata"] = metadata
    write_result(path, cert)
    without_metadata(exact(read_result(path, Dict{String,Any}))) ==
        without_metadata(exact(stored)) || error("$(basename(path)): rewrite changed a number")
    println(basename(path), ": metadata refreshed (", length(metadata["source_sha256"]),
        " model-local sources); every value outside \"metadata\" is unchanged; gap > ",
        cert["gap_lower_bound_decimal"], ", interval bound ", cert["interval_bound_decimal"])
end
