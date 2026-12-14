# Core gap certificates for the frustrated two-leg transverse-field Ising ladder.
#
# For every point in `FrustratedTwoLegTFIM.POINTS`, verifies the exact Hadamard frame equivalence
# and both physical and Hadamard exact RP identities, and computes complete verified 4-rung and
# 8-rung spectra via `GapCertificates.certify_point`, certifying a unique ground state and uniform
# spectral gap for every even L ≥ 4 rungs (N ≥ 8 spins, 4 | N).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_two_leg_tfim/certify.jl [Jx g]
include(joinpath(@__DIR__, "src", "FrustratedTwoLegTFIM.jl"))
using .FrustratedTwoLegTFIM, CertifiedGaps.GapCertificates
using CertifiedGaps.RingModels: verify_rp
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 2 || error("pass either no args or Jx g")
selected(p) = isempty(pos) ||
    (p.Jx == parse(Rational{Int}, pos[1]) && p.g == parse(Rational{Int}, pos[2]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see FrustratedTwoLegTFIM.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    frame_identity(p.Jx, p.g) || error("frame identity failed at (Jx=$(p.Jx), g=$(p.g))")
    verify_rp(physical_model(p.Jx, p.g), physical_rp(p.Jx, p.g)) ||
        error("physical RP failed at (Jx=$(p.Jx), g=$(p.g))")
    model = hadamard_model(p.Jx, p.g)
    path = point_path(ROOT, p.Jx, p.g)
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Jx = p.Jx, g = p.g),
        model_dir = ROOT, sources = SOURCES, rp = hadamard_rp(model, p.Jx))
    row = certificate_row(cert)
    println(basename(path), ": (Jx, g) = ($(p.Jx), $(p.g)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
