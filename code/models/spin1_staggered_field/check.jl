# Checker for the spin-1 staggered-field Heisenberg certificates (coupled n₀ = 6 Ritz seeds).
#
#     julia --project=code/julia code/models/spin1_staggered_field/check.jl          # fast
#     julia --project=code/julia code/models/spin1_staggered_field/check.jl --full   # + fresh Ritz
#
# Checks the exact sublattice rotation, model-local source hashes, stored model, exact RP
# factorization, seed defects, exact rational chain, interval bound, and SHA-256 of each stored
# 12-site partial spectrum. The fast check recomputes the complete 6-site verified spectrum and
# reads the stored 12-site Ritz bounds; `--full` recomputes the 12-site Ritz bounds from scratch.
include(joinpath(@__DIR__, "src", "SpinOneStaggeredField.jl"))
BLAS.set_num_threads(1)

verify_sublattice_rotation() || error("exact sublattice rotation check failed")

full = "--full" in ARGS
stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(certificate_path(h)) for h in FIELDS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for h in FIELDS
    model = site_model(h)
    β0 = SEED_MAP[h]
    path = certificate_path(h)
    partial = partial_spectrum_path(h)
    cert = read_result(path, Dict{String,Any})
    rec = cert["partial_spectrum"]
    rec["path"] == basename(partial) && rec["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, N0)
        large = full ? doubled_ring_bounds(h) : read_partial_spectrum(partial)
        spectra = Dict(N0 => small, 2N0 => large)
        check_point(path, model; n0 = N0, β0, params = Dict("h" => h),
            model_dir = ROOT, rp = site_rp(h), spectra)
    end
    println("h = $h: certificate checked", full ? " with fresh L=12 Ritz" : "",
        " in $(round(seconds; digits = 1)) s")
    flush(stdout)
end

summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
summary["points"] ==
    [certificate_row(read_result(certificate_path(h), Dict{String,Any})) for h in FIELDS] ||
    error("results/summary.json does not match the certificates")
println("all $(length(FIELDS)) certificates and the summary verified")
