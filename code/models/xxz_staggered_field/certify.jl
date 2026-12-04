# Core gap certificates for the spin-1/2 XXZ chain in a staggered field.
#
# For every point in `XXZStaggered.POINTS`, computes the complete verified spectra of the
# 8- and 16-site rings via `GapCertificates.seed_bounds` with two-site U(1) blocking
# (`XXZStaggered.BLOCKING`), adds a 10⁻⁸ defect pad (valid weakening for platform LAPACK
# eigenpair variance), and writes `results/certificate_D<Δ>_h<h>.json` via
# `GapCertificates.certify_point`, together with verified `finite_bridge` gap enclosures at
# L ∈ {4, 6} (extending every bound to every even L ≥ 4).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xxz_staggered_field/certify.jl [Δ h]
include(joinpath(@__DIR__, "src", "XXZStaggered.jl"))
using .XXZStaggered, CertifiedGaps.GapCertificates, CertifiedGaps.RingModels
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

selected = if isempty(ARGS)
    POINTS
elseif length(ARGS) == 2
    Δq, hq = parse(Rational{Int}, ARGS[1]), parse(Rational{Int}, ARGS[2])
    filter(p -> p.Δ == Δq && p.h == hq, POINTS)
else
    error("usage: certify.jl [Δ h]")
end
isempty(selected) && error("no point selected; see XXZStaggered.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15
const UCELL = kron(U_ODD, I2)

for p in selected
    model = site_model(p.Δ, p.h)
    cell = cell_model(model, BLOCKING.cell; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
    is_frame_change(physical_cell_model(p.Δ, p.h), cell, UCELL) ||
        error("Δ = $(p.Δ), h = $(p.h): sublattice frame change fails")
    path = point_path(ROOT, p.Δ, p.h)
    seconds = @elapsed seed = seed_bounds(model, p.n0, p.β0; blocking = BLOCKING, progress = true)
    seed = merge(seed, (; eps_s = padded(seed.eps_s), eps_t = padded(seed.eps_t)))
    bridge_lengths = collect(p.L0:2:(p.n0-2))
    bridge = finite_bridge(p.Δ, p.h, bridge_lengths)
    cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Delta = p.Δ, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = site_rp(model, p.Δ),
        blocking = BLOCKING, seed,
        record = Dict{String,Any}(
            "spectra_seconds" => seconds,
            "defect_padding" => string(PAD),
            "finite_bridge" => bridge))
    bound = max(parse(Rational{BigInt}, cert["gap_lower_bound"]),
        Rational{BigInt}(cert["interval_bound_decimal"]))
    all(b -> parse(Rational{BigInt}, b["gap_lower"]) >= bound, cert["finite_bridge"]) ||
        error("Δ = $(p.Δ), h = $(p.h): bridged gap is below the certified bound")
    row = certificate_row(cert)
    println(basename(path), ": Δ = $(p.Δ), h = $(p.h), (n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
end
