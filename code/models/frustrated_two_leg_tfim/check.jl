# Checker for the frustrated two-leg transverse-field Ising ladder certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_two_leg_tfim/check.jl        # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_two_leg_tfim/check.jl --full # + fresh 4- and 8-rung spectra
#
# Re-verifies source hashes, exact Hadamard frame equivalence, exact physical and Hadamard RP
# identities, exact rational chain, interval bound, and (with --full) complete verified spectra.
include(joinpath(@__DIR__, "src", "FrustratedTwoLegTFIM.jl"))
using .FrustratedTwoLegTFIM, CertifiedGaps.GapCertificates
using CertifiedGaps.RingModels: verify_rp
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.Jx, p.g)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    frame_identity(p.Jx, p.g) || error("frame identity failed at (Jx=$(p.Jx), g=$(p.g))")
    verify_rp(physical_model(p.Jx, p.g), physical_rp(p.Jx, p.g)) ||
        error("physical RP failed at (Jx=$(p.Jx), g=$(p.g))")
    model = hadamard_model(p.Jx, p.g)
    path = point_path(ROOT, p.Jx, p.g)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Jx = p.Jx, g = p.g),
        model_dir = ROOT, sources = SOURCES, rp = hadamard_rp(model, p.Jx),
        spectra = full)
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (spectra replayed)" : " (fast)")
    flush(stdout)
end
