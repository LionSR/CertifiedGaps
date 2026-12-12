# Certifies the quantum XYZ chain in a magnetic field with the shared core: for each parameter
# point in `POINTS` (`src/XYZField.jl`), runs `GapCertificates.certify_point` on the one-site
# physical-basis model at (n₀, β₀) = (8, β₀) using complete verified 8- and 16-site spectra.
# Writes `results/certificate_*.json` and `results/summary.json`.
#     julia --project=code/julia code/models/xyz_field/certify.jl [Jz h]   (default: all 12)
include(joinpath(@__DIR__, "src", "XYZField.jl"))

targets = if isempty(ARGS)
    POINTS
elseif length(ARGS) == 2
    [(-1 // 1, 1 // 2, Rational{Int}(parse_rational(ARGS[1])),
      Rational{Int}(parse_rational(ARGS[2])))]
elseif length(ARGS) == 4
    [(Rational{Int}(parse_rational(ARGS[1])), Rational{Int}(parse_rational(ARGS[2])),
      Rational{Int}(parse_rational(ARGS[3])), Rational{Int}(parse_rational(ARGS[4])))]
else
    error("usage: certify.jl [Jz h | Jx Jy Jz h]")
end

for p in targets
    seconds = @elapsed cert = certify_point(certificate_path(p), xyz_model(p); point(p)...)
    println("CERTIFIED $p: gap >= $(cert["interval_bound_decimal"]) ",
        "(chain > $(cert["gap_lower_bound_decimal"])) ($(round(seconds; digits = 1)) s)")
    flush(stdout)
end

if all(p -> isfile(certificate_path(p)), POINTS)
    write_result(joinpath(ROOT, "results", "summary.json"), Dict(
        "description" =>
            "Seeds and gap bounds of results/certificate_*.json; every even L >= 8 sites",
        "points" => [certificate_row(read_result(certificate_path(p), Dict{String,Any}))
                     for p in POINTS]))
end
