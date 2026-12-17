# Checker for the dimerized spin-1 bilinear-biquadratic chain certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_dimerized/check.jl        # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_dimerized/check.jl --full # + fresh 2- and 4-cell spectra
#
# Re-verifies source hashes, exact 10-factor reflected RP identity, exact rational chain,
# interval bound, and (with --full) complete verified 2- and 4-cell spectra.
include(joinpath(@__DIR__, "src", "BLBQDimerized.jl"))
using .BLBQDimerized, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.λ, p.δ)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    model = dimer_model(p.λ, p.δ)
    path = point_path(ROOT, p.λ, p.δ)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; lambda = p.λ, delta = p.δ),
        model_dir = ROOT, sources = SOURCES, rp = dimer_rp(model, p.λ, p.δ),
        spectra = full)
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (spectra replayed)" : " (fast)")
    flush(stdout)
end
