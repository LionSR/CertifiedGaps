# Checker for the quantum Ashkin-Teller chain certificates (results/certificate_lam*_g*.json).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/ashkin_teller/check.jl
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/ashkin_teller/check.jl --full
#
# Re-verifies source hashes, exact Hadamard frame change, stored rotated model, exact RP identity
# −h = (X⊗I)⊗(X⊗I) + (I⊗X)⊗(I⊗X) + λ (X⊗X)⊗(X⊗X), exact rational chain, interval bound, fresh
# L = 2 finite bridge, and (with --full) complete fresh verified spectra of the 4- and 8-site rings.
include(joinpath(@__DIR__, "src", "AshkinTeller.jl"))
using .AshkinTeller, CertifiedGaps.GapCertificates, CertifiedGaps.RingModels
using CertifiedGaps.Results: read_result
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.λ, p.g)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    model = ashkin_teller(p.λ, p.g)
    is_frame_change(physical_ashkin_teller(p.λ, p.g), model, site_hadamard()) ||
        error("λ = $(p.λ), g = $(p.g): Hadamard frame change fails")
    path = point_path(ROOT, p.λ, p.g)
    cert = read_result(path)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; lambda = p.λ, g = p.g),
        model_dir = ROOT, sources = SOURCES, rp = ashkin_teller_rp(model, p.λ),
        spectra = full)
    bound = max(parse(Rational{BigInt}, fresh["gap_lower_bound"]),
        Rational{BigInt}(fresh["interval_bound_decimal"]))
    stored_bridge = cert["finite_bridge"]
    [parse(Int, b["L"]) for b in stored_bridge] == collect(BRIDGE_LENGTHS) ||
        error("$(basename(path)): bridged lengths are not $(BRIDGE_LENGTHS)")
    for (b, f) in zip(stored_bridge, finite_bridge(p.λ, p.g))
        parse(Rational{BigInt}, b["gap_lower"]) >= bound &&
            parse(Rational{BigInt}, f["gap_lower"]) >= bound ||
            error("$(basename(path)): L = $(f["L"]) gap is not above the certified bound")
    end
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? ", fresh defect upper ends $(fresh["defect_s_upper"]), $(fresh["defect_t_upper"])" :
        "")
end
