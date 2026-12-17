# Verify all stored certificates for the 3-state Potts chain in transverse and longitudinal
# fields.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/potts3_longitudinal/check.jl [--full]

include(joinpath(@__DIR__, "src", "Potts3Longitudinal.jl"))
using .Potts3Longitudinal
using CertifiedGaps.Results: read_result
const M = Potts3Longitudinal

full = "--full" in ARGS
summary = read_result(M.summary_path())
length(summary["points"]) == length(M.POINTS) ||
    error("summary.json point count mismatch")

for (idx, pt) in enumerate(M.POINTS)
    _, cert = M.check(pt; full)
    row = summary["points"][idx]
    row["g"] == M.str(pt.g) || error("summary g mismatch at $idx")
    row["h"] == M.str(pt.h) || error("summary h mismatch at $idx")
    row["gap_lower_bound"] == cert["gap_lower_bound"] ||
        error("summary gap_lower_bound mismatch at $idx")
    row["interval_bound_decimal"] == cert["interval_bound_decimal"] ||
        error("summary interval_bound_decimal mismatch at $idx")
    println("OK g=$(M.yaml_rat(pt.g)) h=$(M.yaml_rat(pt.h)) " *
        "n0=$(pt.n0) beta0=$(M.yaml_rat(pt.beta0)) -> " *
        "gap >= $(cert["interval_bound_decimal"]) " *
        "(chain > $(cert["chain"]["gap_strict_lower_decimal"]))")
end
println("All $(length(M.POINTS)) 3-state Potts longitudinal certificates verified" *
    (full ? " (--full)." : "."))
