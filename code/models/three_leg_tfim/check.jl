# Checker for the three-leg TFIM ladder certificates (coupled odd seed n₀ = 3 rungs).
#
#     julia --project=code/julia code/models/three_leg_tfim/check.jl          # fast
#     julia --project=code/julia code/models/three_leg_tfim/check.jl --full   # + fresh L=6 Ritz
#
# Checks model-local source hashes, stored model, exact RP factorization, positive_transfer field,
# seed defects, exact rational chain, interval bound, and SHA-256 of each stored 6-rung partial
# spectrum. Fast mode recomputes the complete 3-rung verified spectrum and reads the stored 6-rung
# Ritz bounds; `--full` recomputes the 6-rung Ritz bounds from scratch.
include(joinpath(@__DIR__, "src", "ThreeLegTFIM.jl"))
BLAS.set_num_threads(1)

full = "--full" in ARGS
stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(certificate_path(g)) for g in FIELDS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for g in FIELDS
    model = ladder_model(g)
    β0 = SEED_MAP[g]
    path = certificate_path(g)
    partial = partial_spectrum_path(g)
    cert = read_result(path, Dict{String,Any})
    rec = cert["partial_spectrum"]
    rec["path"] == basename(partial) && rec["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, N0)
        large = full ? doubled_ring_bounds(g) : read_partial_spectrum(partial)
        spectra = Dict(N0 => small, 2N0 => large)
        check_point(path, model; n0 = N0, β0, params = Dict("g" => g),
            model_dir = ROOT, rp = ladder_rp(g), positive_transfer = POSITIVE_TRANSFER, spectra)
    end
    println("g = $g: certificate checked", full ? " with fresh L=6 Ritz" : "",
        " in $(round(seconds; digits = 1)) s")
    flush(stdout)
end

summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
summary["points"] ==
    [certificate_row(read_result(certificate_path(g), Dict{String,Any})) for g in FIELDS] ||
    error("results/summary.json does not match the certificates")
println("all $(length(FIELDS)) certificates and the summary verified")
