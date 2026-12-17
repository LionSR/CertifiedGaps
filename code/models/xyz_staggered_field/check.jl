# Checker for the spin-1/2 XYZ chain in a staggered field certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xyz_staggered_field/check.jl        # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xyz_staggered_field/check.jl --full # + fresh 6- and 12-site spectra
#
# Re-verifies source hashes, exact real RP identity, exact rational chain, interval bound,
# and (with --full) complete verified 6- and 12-site spectra.
include(joinpath(@__DIR__, "src", "XYZStaggeredField.jl"))
using .XYZStaggeredField, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.Jx, p.Jy, p.Jz, p.h)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    model = site_model(p.Jx, p.Jy, p.Jz, p.h)
    path = point_path(ROOT, p.Jx, p.Jy, p.Jz, p.h)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Jx = p.Jx, Jy = p.Jy, Jz = p.Jz, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = site_rp(model, p.Jx, p.Jy, p.Jz),
        spectra = full)
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (spectra replayed)" : " (fast)")
    flush(stdout)
end
