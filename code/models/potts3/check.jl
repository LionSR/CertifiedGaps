# Checker for the 3-state quantum Potts chain certificates (results/certificate_g*.json).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3/check.jl        # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3/check.jl --full # + Ritz
#
# Re-verifies source hashes, stored model, exact RP identity −h = 2 C₁⊗C₁ + 6 C₂⊗C₂, exact
# rational chain, interval bound, fresh 6-site spectrum + stored (or with --full, freshly
# recomputed) 12-site Ritz bounds, and the L ∈ {2, 4} finite bridge.
include(joinpath(@__DIR__, "src", "Potts3.jl"))
include(joinpath(@__DIR__, "src", "RitzSeeds.jl"))
using .Potts3, .RitzSeeds, CertifiedGaps.GapCertificates
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum
using CertifiedGaps.Results: read_result, sha256_file
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(ritz_point_path(ROOT, p.g)) for p in RITZ_POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in RITZ_POINTS
    model = potts3(p.g)
    path = ritz_point_path(ROOT, p.g)
    cert = read_result(path)
    record = cert["partial_spectrum"]
    partial = partial_spectrum_path(ROOT, p.g)
    record["path"] == basename(partial) && record["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    large = full ? doubled_ring_bounds(p.g; progress = true) : read_partial_spectrum(partial)
    spectra = Dict(p.n0 => verified_ring_spectrum(model, p.n0), 2p.n0 => large)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0, params = (; g = p.g),
        model_dir = ROOT, sources = SOURCES, rp = potts3_rp(model), spectra)
    bound = max(parse(Rational{BigInt}, fresh["gap_lower_bound"]),
        Rational{BigInt}(fresh["interval_bound_decimal"]))
    stored_bridge = cert["finite_bridge"]
    [parse(Int, b["L"]) for b in stored_bridge] == collect(BRIDGE_LENGTHS) ||
        error("$(basename(path)): bridged lengths are not $(BRIDGE_LENGTHS)")
    for (b, f) in zip(stored_bridge, finite_bridge(p.g))
        parse(Rational{BigInt}, b["gap_lower"]) >= bound &&
            parse(Rational{BigInt}, f["gap_lower"]) >= bound ||
            error("$(basename(path)): the L = $(f["L"]) gap is not above the certified bound")
    end
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        ", defect upper ends from ", full ? "fresh" : "stored", " Ritz bounds ",
        "$(fresh["defect_s_upper"]), $(fresh["defect_t_upper"])")
end
