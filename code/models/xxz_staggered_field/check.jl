# Checker for the spin-1/2 XXZ chain in a staggered field (results/certificate_D*_h*.json).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xxz_staggered_field/check.jl
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xxz_staggered_field/check.jl --full
#
# Re-verifies source hashes, exact sublattice cell frame change, stored rotated model, exact RP
# identity −h_rot = S^x⊗S^x + J⊗J + Δ S^z⊗S^z, exact rational chain, interval bound, fresh
# L ∈ {4, 6} finite bridge, and (with --full) complete fresh verified 8- and 16-site spectra.
include(joinpath(@__DIR__, "src", "XXZStaggered.jl"))
using .XXZStaggered, CertifiedGaps.GapCertificates, CertifiedGaps.RingModels
using CertifiedGaps.Results: read_result
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__
full = "--full" in ARGS
const UCELL = kron(U_ODD, I2)

stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [basename(point_path(ROOT, p.Δ, p.h)) for p in POINTS]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

for p in POINTS
    model = site_model(p.Δ, p.h)
    cell = cell_model(model, BLOCKING.cell; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
    is_frame_change(physical_cell_model(p.Δ, p.h), cell, UCELL) ||
        error("Δ = $(p.Δ), h = $(p.h): sublattice frame change fails")
    path = point_path(ROOT, p.Δ, p.h)
    cert = read_result(path)
    fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Delta = p.Δ, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = site_rp(model, p.Δ),
        blocking = BLOCKING, spectra = full)
    bound = max(parse(Rational{BigInt}, fresh["gap_lower_bound"]),
        Rational{BigInt}(fresh["interval_bound_decimal"]))
    expected_lengths = collect(p.L0:2:(p.n0-2))
    stored_bridge = cert["finite_bridge"]
    [parse(Int, b["L"]) for b in stored_bridge] == expected_lengths ||
        error("$(basename(path)): bridged lengths are not $expected_lengths")
    for (b, f) in zip(stored_bridge, finite_bridge(p.Δ, p.h, expected_lengths))
        parse(Rational{BigInt}, b["gap_lower"]) >= bound &&
            parse(Rational{BigInt}, f["gap_lower"]) >= bound ||
            error("$(basename(path)): L = $(f["L"]) gap is not above the certified bound")
    end
    println(basename(path), ": OK, gap > ", fresh["gap_lower_bound"],
        ", interval bound ", fresh["interval_bound_decimal"],
        full ? ", fresh defect upper ends $(fresh["defect_s_upper"]), $(fresh["defect_t_upper"])" :
        "")
end
