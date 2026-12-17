# Checker for the spin-1 BLBQ chain with single-ion anisotropy certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_largeD/check.jl        # fast: fresh 6-site spectrum + stored Ritz
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_largeD/check.jl --full # + fresh 12-site Rayleigh-Ritz bounds
#
# Re-verifies source hashes, exact 10-factor Cartesian RP identity, stored partial-spectrum
# SHA-256, exact rational chain, interval bound, and coupled seed defects from fresh 6-site
# spectra and (stored or freshly recomputed) 12-site Ritz bounds.
include(joinpath(@__DIR__, "src", "SpinOneBLBQLargeD.jl"))
using .SpinOneBLBQLargeD, CertifiedGaps.GapCertificates, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds: read_partial_spectrum
using CertifiedGaps.Results: read_result, sha256_file
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.lambda, p.D)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    model = blbq_largeD_model(p.lambda, p.D)
    rp = blbq_largeD_rp(model, p.lambda)
    path = point_path(ROOT, p.lambda, p.D)
    ppath = partial_spectrum_path(ROOT, p.lambda, p.D)
    cert = read_result(path)
    cs = cert["coupled_seed"]
    cs["partial_spectrum_file"] == "results/" * basename(ppath) ||
        error("partial spectrum path mismatch for (lambda=$(p.lambda), D=$(p.D))")
    cs["partial_spectrum_sha256"] == sha256_file(ppath) ||
        error("partial spectrum hash mismatch for (lambda=$(p.lambda), D=$(p.D))")
    small = verified_ring_spectrum(model, p.n0)
    large = full ? doubled_ring_bounds(p.lambda, p.D) : read_partial_spectrum(ppath)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; lambda = p.lambda, D = p.D),
        model_dir = ROOT, sources = SOURCES, rp,
        spectra = Dict(p.n0 => small, 2 * p.n0 => large))
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (Ritz replayed)" : " (fast)")
    flush(stdout)
end
