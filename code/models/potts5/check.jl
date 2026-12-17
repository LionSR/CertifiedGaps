# Checker for the 5-state quantum Potts chain certificates.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/potts5/check.jl        # fast: fresh 4-site spectrum + stored 8-site Ritz
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/potts5/check.jl --full # + fresh 8-site Rayleigh-Ritz bounds
#
# Re-verifies source hashes, exact Q(omega_5) DFT frame equivalence, exact physical and dual RP
# identities, stored partial-spectrum SHA-256, exact rational chain, interval bound, and coupled
# seed defects from fresh 4-site spectra and (stored or freshly recomputed) 8-site Ritz bounds.
include(joinpath(@__DIR__, "src", "Potts5.jl"))
using .Potts5, CertifiedGaps.GapCertificates, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds: read_partial_spectrum
using CertifiedGaps.Results: read_result, sha256_file
using CertifiedGaps.RingModels: verify_rp
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.g)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    dft_frame_identity(p.g) || error("exact Q(omega_5) DFT frame identity failed at g = $(p.g)")
    verify_rp(physical_model(p.g), physical_rp(p.g)) || error("physical RP failed at g = $(p.g)")
    model = dual_model(p.g)
    rp = dual_rp(model)
    path = point_path(ROOT, p.g)
    ppath = partial_spectrum_path(ROOT, p.g)
    cert = read_result(path)
    cs = cert["coupled_seed"]
    cs["partial_spectrum_file"] == "results/" * basename(ppath) ||
        error("partial spectrum path mismatch for g = $(p.g)")
    cs["partial_spectrum_sha256"] == sha256_file(ppath) ||
        error("partial spectrum hash mismatch for g = $(p.g)")
    small = verified_ring_spectrum(model, p.n0)
    large = full ? doubled_ring_bounds(p.g) : read_partial_spectrum(ppath)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0, params = (; g = p.g),
        model_dir = ROOT, sources = SOURCES, rp,
        spectra = Dict(p.n0 => small, 2 * p.n0 => large))
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? " (Ritz replayed)" : " (fast)")
    flush(stdout)
end
