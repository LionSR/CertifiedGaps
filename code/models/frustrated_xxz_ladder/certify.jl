# Core gap certificates for the frustrated two-leg spin-1/2 XXZ ladder.
#
# For every point in `FrustratedXXZLadder.POINTS`, verifies the exact physical-basis reflected RP
# identity (F = (2i S^y) ⊗ (2i S^y)) and computes complete verified 4-rung and 8-rung spectra via
# `GapCertificates.certify_point`, certifying a unique ground state and uniform spectral gap for
# every even L ≥ 4 rungs (N ≥ 8 spins, 4 | N).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_xxz_ladder/certify.jl [Jx Δ Jperp]
include(joinpath(@__DIR__, "src", "FrustratedXXZLadder.jl"))
using .FrustratedXXZLadder, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 3 || error("pass either no args or Jx Δ Jperp")
selected(p) = isempty(pos) || (
    p.Jx == parse(Rational{Int}, pos[1]) &&
    p.Δ == parse(Rational{Int}, pos[2]) &&
    p.Jperp == parse(Rational{Int}, pos[3])
)
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see FrustratedXXZLadder.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    model = ladder_model(p.Jx, p.Δ, p.Jperp)
    path = point_path(ROOT, p.Jx, p.Δ, p.Jperp)
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Jx = p.Jx, Delta = p.Δ, Jperp = p.Jperp),
        model_dir = ROOT, sources = SOURCES, rp = ladder_rp(model, p.Jx, p.Δ))
    row = certificate_row(cert)
    println(basename(path), ": (Jx, Δ, J⊥) = ($(p.Jx), $(p.Δ), $(p.Jperp)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
