# Verify all stored certificates for the dimerized spin-1 XXZ chain.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/check.jl
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/spin1_dimerized_xxz/check.jl --full

include(joinpath(@__DIR__, "src", "SpinOneDimerizedXXZ.jl"))
using .SpinOneDimerizedXXZ
using CertifiedGaps.Results: read_result
const M = SpinOneDimerizedXXZ

full = "--full" in ARGS
summary = read_result(M.summary_path())
length(summary["points"]) == length(M.POINTS) ||
    error("summary.json point count mismatch")

for (idx, pt) in enumerate(M.POINTS)
    _, cert = M.check(pt; full)
    row = summary["points"][idx]
    row["Delta"] == M.str(pt.Delta) || error("summary Delta mismatch at $idx")
    row["delta"] == M.str(pt.delta) || error("summary delta mismatch at $idx")
    row["gap_lower_bound"] == cert["gap_lower_bound"] ||
        error("summary gap_lower_bound mismatch at $idx")
    row["interval_bound_decimal"] == cert["interval_bound_decimal"] ||
        error("summary interval_bound_decimal mismatch at $idx")
    println("OK Delta=$(M.yaml_rat(pt.Delta)) delta=$(M.yaml_rat(pt.delta)) " *
        "n0=$(pt.n0) beta0=$(M.yaml_rat(pt.beta0)) -> " *
        "gap >= $(cert["interval_bound_decimal"]) " *
        "(chain > $(cert["chain"]["gap_strict_lower_decimal"]))")
end
println("All $(length(M.POINTS)) dimerized spin-1 XXZ certificates verified" *
    (full ? " (--full)." : "."))
