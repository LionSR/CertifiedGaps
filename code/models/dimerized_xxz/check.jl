# Checker for the dimerized spin-1/2 XXZ chain certificates (core format, complete n₀ = 4).
#
#     julia --project=code/julia code/models/dimerized_xxz/check.jl          # exact parts
#     julia --project=code/julia code/models/dimerized_xxz/check.jl --full   # + L = 4, 8 spectra
#
# Checks the exact intra-cell frame change, model-local source hashes, stored model, exact
# reflected RP identity, seed defects, exact rational chain, interval bound, and summary.json.
# `--full` also replays every 4- and 8-cell verified spectrum from scratch.
include(joinpath(@__DIR__, "src", "DimerizedXXZ.jl"))
BLAS.set_num_threads(1)

full = "--full" in ARGS
stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(certificate_path(p)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    is_frame_change(physical_model(p), rotated_model(p), U_CELL) ||
        error("$p: exact frame change failed")
    seconds = @elapsed check_point(certificate_path(p), rotated_model(p); point(p)...,
        spectra = full)
    println("$p: certificate checked", full ? " with spectra" : "",
        " in $(round(seconds; digits = 1)) s")
    flush(stdout)
end

summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
summary["points"] ==
    [certificate_row(read_result(certificate_path(p), Dict{String,Any})) for p in POINTS] ||
    error("results/summary.json does not match the certificates")
println("all $(length(POINTS)) certificates and the summary verified")
