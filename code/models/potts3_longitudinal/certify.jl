# Generate all certified gap bounds for the 3-state Potts chain in transverse and longitudinal
# fields.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/potts3_longitudinal/certify.jl

include(joinpath(@__DIR__, "src", "Potts3Longitudinal.jl"))
using .Potts3Longitudinal
using CertifiedGaps.Results: read_result
const M = Potts3Longitudinal

rows = Vector{Dict{String,Any}}()
for pt in M.POINTS
    println("=== Certifying g = $(pt.g), h = $(pt.h), n0 = $(pt.n0), beta0 = $(pt.beta0) ===")
    t = @elapsed M.certify(pt; progress = false)
    cert = read_result(M.certificate_path(pt.g, pt.h, pt.n0))
    b = cert["interval_bound_decimal"]
    c = cert["chain"]["gap_strict_lower_decimal"]
    println("  certified gap >= $b (chain > $c) in $(round(t; digits = 2)) s")
    push!(rows, Dict{String,Any}(
        "g" => M.str(pt.g),
        "h" => M.str(pt.h),
        "n0" => pt.n0,
        "beta0" => M.str(pt.beta0),
        "eps_s" => cert["seed"]["eps_s"],
        "eps_t" => cert["seed"]["eps_t"],
        "gap_lower_bound" => cert["gap_lower_bound"],
        "interval_bound_decimal" => b,
        "chain_bound_decimal" => c,
        "max_radius_n0" => cert["spectra"][string(pt.n0)]["max_radius_decimal"],
        "max_radius_2n0" => cert["spectra"][string(2 * pt.n0)]["max_radius_decimal"],
        "certificate" => basename(M.certificate_path(pt.g, pt.h, pt.n0)),
    ))
end
M.write_summary(rows)
println("Wrote $(length(rows)) certificates and summary.json.")
