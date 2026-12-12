# Checker for the quantum XYZ chain in a magnetic field (core format, one per parameter point).
#
#     julia --project=code/julia code/models/xyz_field/check.jl          # exact parts
#     julia --project=code/julia code/models/xyz_field/check.jl --full   # + 8- and 16-site spectra
#
# For every point, `check_point` requires the model-local source hashes, the stored model, RP
# data, seed and params to match `src/XYZField.jl`, and reruns the RP identity, the exact rational
# chain and the interval bound. `--full` also rebuilds and re-verifies the 8- and 16-site spectra
# of every point and requires the fresh defects to be at most the stored εₛ, εₜ. Finally
# `results/summary.json` must list exactly the certificates' rows.
include(joinpath(@__DIR__, "src", "XYZField.jl"))

full = "--full" in ARGS
for p in POINTS
    seconds = @elapsed check_point(certificate_path(p), xyz_model(p); point(p)..., spectra = full)
    println("$p: certificate checked", full ? " with spectra" : "",
        " in $(round(seconds; digits = 1)) s")
    flush(stdout)
end

summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
summary["points"] ==
    [certificate_row(read_result(certificate_path(p), Dict{String,Any})) for p in POINTS] ||
    error("results/summary.json does not match the certificates")
println("all $(length(POINTS)) certificates and the summary verified")
