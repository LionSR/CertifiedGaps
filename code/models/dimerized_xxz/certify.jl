# Certifies the dimerized spin-1/2 XXZ chain with the shared core: for each `(Delta, delta)` in
# `POINTS` (`src/DimerizedXXZ.jl`), checks the exact intra-cell frame change and runs
# `GapCertificates.certify_point` on the rotated two-spin cell model at (n₀, β₀) = (4, β₀) using
# complete verified 4- and 8-cell (8- and 16-spin) spectra.
# Writes `results/certificate_Delta*_delta*.json` and `results/summary.json`.
#     julia --project=code/julia code/models/dimerized_xxz/certify.jl [Delta delta]
include(joinpath(@__DIR__, "src", "DimerizedXXZ.jl"))
BLAS.set_num_threads(1)

targets = if isempty(ARGS)
    POINTS
elseif length(ARGS) == 2
    [(Rational{Int}(parse_rational(ARGS[1])), Rational{Int}(parse_rational(ARGS[2])))]
else
    error("usage: certify.jl [Delta delta]")
end

for p in targets
    is_frame_change(physical_model(p), rotated_model(p), U_CELL) ||
        error("$p: exact frame change failed")
    seconds = @elapsed cert = certify_point(certificate_path(p), rotated_model(p); point(p)...)
    println("CERTIFIED $p: gap >= $(cert["interval_bound_decimal"]) ",
        "(chain > $(cert["gap_lower_bound_decimal"])) ($(round(seconds; digits = 1)) s)")
    flush(stdout)
end

if all(p -> isfile(certificate_path(p)), POINTS)
    write_result(joinpath(ROOT, "results", "summary.json"), Dict(
        "description" =>
            "Seeds and gap bounds of results/certificate_Delta*_delta*.json; " *
            "every even L >= 4 cells (N >= 8 spins)",
        "points" => [certificate_row(read_result(certificate_path(p), Dict{String,Any}))
                     for p in POINTS]))
end
