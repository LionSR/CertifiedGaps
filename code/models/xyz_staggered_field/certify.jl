# Core gap certificates for the spin-1/2 XYZ chain in a staggered field.
#
# For every point in `XYZStaggeredField.POINTS`, verifies the exact 3-factor real RP identity
# in the sublattice-rotated 1-site frame (F = I₂, zero shift) and computes complete verified
# 6-site and 12-site spectra via `GapCertificates.certify_point`, certifying a unique ground
# state and uniform spectral gap for every even L ≥ 6 sites.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xyz_staggered_field/certify.jl [Jx Jy Jz h]
include(joinpath(@__DIR__, "src", "XYZStaggeredField.jl"))
using .XYZStaggeredField, CertifiedGaps.GapCertificates
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 4 || error("pass either no args or Jx Jy Jz h")
selected(p) = isempty(pos) ||
    (p.Jx == parse(Rational{Int}, pos[1]) && p.Jy == parse(Rational{Int}, pos[2]) &&
     p.Jz == parse(Rational{Int}, pos[3]) && p.h == parse(Rational{Int}, pos[4]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see XYZStaggeredField.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    model = site_model(p.Jx, p.Jy, p.Jz, p.h)
    path = point_path(ROOT, p.Jx, p.Jy, p.Jz, p.h)
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Jx = p.Jx, Jy = p.Jy, Jz = p.Jz, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = site_rp(model, p.Jx, p.Jy, p.Jz))
    row = certificate_row(cert)
    println(basename(path), ": (Jx, Jy, Jz, h) = ($(p.Jx), $(p.Jy), $(p.Jz), $(p.h)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
