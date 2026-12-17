# Refreshes only the provenance metadata of the 30 stored complete-spectrum n₀ = 6 certificates
# (`LongitudinalCertificate.points()`) without changing any certified number. Every field outside
# "metadata" is re-derived via `certify_gap` from the stored seed and required to match the stored
# JSON exactly (via `parse_exact_json`).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/tfim_longitudinal/scripts/refresh_metadata.jl
include(joinpath(@__DIR__, "..", "src", "LongitudinalCertificate.jl"))
using .LongitudinalCertificate, CertifiedGaps, CertifiedGaps.GapCertificates
using CertifiedGaps.Results: read_result, write_result, model_metadata, parse_exact_json
using CertifiedGaps.ExactArithmetic: parse_rational
using JSON3
const C = LongitudinalCertificate

exact(data) = parse_exact_json(sprint(JSON3.pretty, data))
without_metadata(d) = Dict(k => v for (k, v) in d if k != "metadata")

for (g, h) in C.points()
    path = C.certificate_path(g, h)
    stored = read_result(path, Dict{String,Any})
    s = stored["seed"]
    (haskey(s, "route") || haskey(s, "positive_transfer") || haskey(stored, "blocking")) &&
        error("$(basename(path)): unexpected seed record")
    seed = (; n0 = C.N0, β0 = parse_rational(s["beta0"]), blocking = nothing,
        positive_transfer = "", eps_s = parse_rational(s["eps_s"]),
        eps_t = parse_rational(s["eps_t"]), log_partition = stored["log_partition"],
        spectra = stored["spectra"])
    model = C.longitudinal(g, h)
    cert = certify_gap(model; n0 = C.N0, β0 = C.BETA0[(g, h)], params = Dict("g" => g, "h" => h),
        rp = C.rp(model), seed)
    exact(cert) == without_metadata(exact(stored)) ||
        error("$(basename(path)): the re-derived certificate differs from the stored one")
    old = stored["metadata"]
    metadata = model_metadata(C.ROOT, old["config"]; C.SOURCES..., packages = (CertifiedGaps,),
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
        " model-local sources); unchanged outside metadata; interval ",
        cert["interval_bound_decimal"])
end
C.check_seed_table()
println("All 30 complete-spectrum certificates refreshed and seeds.json verified.")
