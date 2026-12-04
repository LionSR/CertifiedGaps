# Core gap certificates for the quantum Ashkin-Teller chain (`AshkinTeller.ashkin_teller(λ, g)`).
#
# For every point in `AshkinTeller.POINTS`, computes the complete verified spectra of the
# 4- and 8-site rings via `GapCertificates.seed_bounds`, adds a 10⁻⁸ defect pad (valid weakening
# for platform LAPACK eigenpair variance), and writes `results/certificate_lam<λ>_g<g>.json` via
# `GapCertificates.certify_point`, together with the verified `finite_bridge` for L = 2 (extending
# every bound to every even L ≥ 2).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/ashkin_teller/certify.jl [λ g]
include(joinpath(@__DIR__, "src", "AshkinTeller.jl"))
using .AshkinTeller, CertifiedGaps.GapCertificates, CertifiedGaps.RingModels
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

selected = if isempty(ARGS)
    POINTS
elseif length(ARGS) == 2
    λq, gq = parse(Rational{Int}, ARGS[1]), parse(Rational{Int}, ARGS[2])
    filter(p -> p.λ == λq && p.g == gq, POINTS)
else
    error("usage: certify.jl [λ g]")
end
isempty(selected) && error("no point selected; see AshkinTeller.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

for p in selected
    model = ashkin_teller(p.λ, p.g)
    is_frame_change(physical_ashkin_teller(p.λ, p.g), model, site_hadamard()) ||
        error("λ = $(p.λ), g = $(p.g): Hadamard frame change fails")
    path = point_path(ROOT, p.λ, p.g)
    seconds = @elapsed seed = seed_bounds(model, p.n0, p.β0; progress = true)
    seed = merge(seed, (; eps_s = padded(seed.eps_s), eps_t = padded(seed.eps_t)))
    cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; lambda = p.λ, g = p.g),
        model_dir = ROOT, sources = SOURCES, rp = ashkin_teller_rp(model, p.λ), seed,
        record = Dict{String,Any}(
            "spectra_seconds" => seconds,
            "defect_padding" => string(PAD),
            "finite_bridge" => finite_bridge(p.λ, p.g)))
    bound = max(parse(Rational{BigInt}, cert["gap_lower_bound"]),
        Rational{BigInt}(cert["interval_bound_decimal"]))
    all(b -> parse(Rational{BigInt}, b["gap_lower"]) >= bound, cert["finite_bridge"]) ||
        error("λ = $(p.λ), g = $(p.g): L = 2 bridged gap is below the certified bound")
    row = certificate_row(cert)
    println(basename(path), ": λ = $(p.λ), g = $(p.g), (n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
end
