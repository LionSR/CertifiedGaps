# Core gap certificates for the dimerized spin-1 bilinear-biquadratic chain.
#
# For every point in `BLBQDimerized.POINTS`, verifies the exact 10-factor Cartesian reflected RP
# identity (F = SWAP9, zero shift) and computes complete verified 2-cell and 4-cell spectra
# (4 and 8 spins) via `GapCertificates.certify_point`, certifying a unique ground state and
# uniform spectral gap for every even L ≥ 2 cells (N ≥ 4 spins, 4 | N).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_dimerized/certify.jl [λ δ]
include(joinpath(@__DIR__, "src", "BLBQDimerized.jl"))
using .BLBQDimerized, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 2 || error("pass either no args or λ δ")
selected(p) = isempty(pos) ||
    (p.λ == parse(Rational{Int}, pos[1]) && p.δ == parse(Rational{Int}, pos[2]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see BLBQDimerized.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    model = dimer_model(p.λ, p.δ)
    path = point_path(ROOT, p.λ, p.δ)
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; lambda = p.λ, delta = p.δ),
        model_dir = ROOT, sources = SOURCES, rp = dimer_rp(model, p.λ, p.δ))
    row = certificate_row(cert)
    println(basename(path), ": (λ, δ) = ($(p.λ), $(p.δ)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
