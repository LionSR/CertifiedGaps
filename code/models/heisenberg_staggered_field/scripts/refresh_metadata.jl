# Refreshes only the provenance metadata of the stored complete-spectrum n₀ = 8 certificates
# (`SEEDS`, results/certificate_<h>.json) after editing model-local sources, without changing
# any certified number. Every field outside "metadata" is re-derived via `certify_gap` from the
# stored seed and required to match the stored JSON exactly (via `parse_exact_json`).
#
#     julia --project=code/julia code/models/heisenberg_staggered_field/scripts/refresh_metadata.jl
include(joinpath(@__DIR__, "..", "src", "common.jl"))
using CertifiedGaps.Results: parse_exact_json
using JSON3

exact(data) = parse_exact_json(sprint(JSON3.pretty, data))
without_metadata(d) = Dict(k => v for (k, v) in d if k != "metadata")

fields = isempty(ARGS) ? FIELDS : [parse_rational(a) for a in ARGS]
for h in fields
    path = certificate_path(h)
    stored = read_result(path, Dict{String,Any})
    s = stored["seed"]
    (haskey(s, "route") || haskey(s, "positive_transfer")) &&
        error("$(basename(path)): unexpected seed record")
    seed = (; n0 = N0, β0 = parse_rational(s["beta0"]), blocking = stored["blocking"],
        positive_transfer = "", eps_s = parse_rational(s["eps_s"]),
        eps_t = parse_rational(s["eps_t"]), log_partition = stored["log_partition"],
        spectra = stored["spectra"])
    cert = certify_gap(site_model(h); n0 = N0, β0 = Dict(SEEDS)[h], params = Dict("h" => h),
        rp = site_rp(h), blocking = BLOCKING, seed)
    exact(cert) == without_metadata(exact(stored)) ||
        error("$(basename(path)): the re-derived certificate differs from the stored one")
    old = stored["metadata"]
    metadata = model_metadata(ROOT, old["config"]; SOURCES..., packages = (CertifiedGaps,),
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
