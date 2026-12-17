# Core gap certificates for the dimerized spin-1/2 Heisenberg chain in a staggered field.
#
# For every point in `DimerizedHeisenbergStaggered.POINTS`, verifies the exact intra-cell frame
# equivalence and computes the complete verified spectra of the 4-cell (8-spin) and 8-cell
# (16-spin) rings via `GapCertificates.certify_point`, certifying a unique ground state and
# uniform spectral gap for every even L ≥ 4 cells (N ≥ 8 spins, 4 | N).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/dimerized_heisenberg_staggered/certify.jl [delta h]
include(joinpath(@__DIR__, "src", "DimerizedHeisenbergStaggered.jl"))
using .DimerizedHeisenbergStaggered, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 2 || error("pass either no args or delta h")
selected(p) = isempty(pos) ||
    (p.delta == parse(Rational{Int}, pos[1]) && p.h == parse(Rational{Int}, pos[2]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see DimerizedHeisenbergStaggered.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    frame_identity(p.delta, p.h) || error("frame identity failed at (delta=$(p.delta), h=$(p.h))")
    model = rotated_model(p.delta, p.h)
    path = point_path(ROOT, p.delta, p.h)
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; delta = p.delta, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = rotated_rp(model, p.delta))
    row = certificate_row(cert)
    println(basename(path), ": (delta, h) = ($(p.delta), $(p.h)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
