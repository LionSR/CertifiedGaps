# Checker for the spin-1 XXZ chain in a staggered field certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_xxz_staggered_field/check.jl        # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_xxz_staggered_field/check.jl --full # + fresh 12-site Ritz bounds
#
# Re-verifies source hashes, exact sublattice π-rotation frame equivalence, exact rotated-frame
# RP identity, fresh 6-site complete spectrum, SHA-256 of stored 12-site Ritz bounds (or fresh
# 12-site Ritz bounds with --full), exact rational chain, and interval bound.
include(joinpath(@__DIR__, "src", "SpinOneXXZStaggered.jl"))
using .SpinOneXXZStaggered, CertifiedGaps.GapCertificates
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum
using CertifiedGaps.Results: read_result, sha256_file
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.Δ, p.h)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    frame_identity(p.Δ, p.h) || error("sublattice frame identity failed at (Δ=$(p.Δ), h=$(p.h))")
    model = rotated_model(p.Δ, p.h)
    path = point_path(ROOT, p.Δ, p.h)
    cert = read_result(path)
    rec = cert["partial_spectrum"]
    partial = partial_spectrum_path(ROOT, p.Δ, p.h)
    rec["path"] == basename(partial) && rec["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    large = full ? doubled_ring_bounds(p.Δ, p.h) : read_partial_spectrum(partial)
    spectra = Dict(p.n0 => verified_ring_spectrum(model, p.n0), 2p.n0 => large)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Delta = p.Δ, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = rotated_rp(model, p.Δ), spectra)
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (fresh Ritz)" : " (stored Ritz)")
    flush(stdout)
end
