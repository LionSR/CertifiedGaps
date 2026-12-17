# Generate all certified gap bounds for the dimerized spin-1 XXZ chain.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/certify.jl

include(joinpath(@__DIR__, "src", "SpinOneDimerizedXXZ.jl"))
using .SpinOneDimerizedXXZ
using CertifiedGaps.Results: read_result
const M = SpinOneDimerizedXXZ

rows = Vector{Dict{String,Any}}()
for pt in M.POINTS
    println("=== Certifying Delta = $(pt.Delta), delta = $(pt.delta), " *
        "n0 = $(pt.n0), beta0 = $(pt.beta0) ===")
    t = @elapsed M.certify(pt; progress = false)
    cert = read_result(M.certificate_path(pt.Delta, pt.delta, pt.n0))
    b = cert["interval_bound_decimal"]
    c = cert["chain"]["gap_strict_lower_decimal"]
    println("  certified gap >= $b (chain > $c) in $(round(t; digits = 2)) s")
    push!(rows, Dict{String,Any}(
        "Delta" => M.str(pt.Delta),
        "delta" => M.str(pt.delta),
        "n0" => pt.n0,
        "beta0" => M.str(pt.beta0),
        "eps_s" => cert["seed"]["eps_s"],
        "eps_t" => cert["seed"]["eps_t"],
        "gap_lower_bound" => cert["gap_lower_bound"],
        "interval_bound_decimal" => b,
        "chain_bound_decimal" => c,
        "max_radius_n0" => cert["spectra"][string(pt.n0)]["max_radius_decimal"],
        "max_radius_2n0" => cert["spectra"][string(2 * pt.n0)]["max_radius_decimal"],
        "certificate" => basename(M.certificate_path(pt.Delta, pt.delta, pt.n0)),
    ))
end
M.write_summary(rows)
println("Wrote $(length(rows)) certificates and summary.json.")
