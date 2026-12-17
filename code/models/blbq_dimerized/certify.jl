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

# Rational upper enclosures supported by both the submitted and independent spectral runs.
# Keep the same Lean assumptions and displayed bounds when regenerating these records.
const REPLAY_CAPS = Dict(
    (1 // 4, 9 // 10) => ("11192116076951//500000000000000", "10384184665727//500000000000000"),
    (1 // 4, 4 // 5) => ("70957920910711//800000000000000", "150249301128111//3200000000000000"),
    (1 // 4, 3 // 4) => ("144220722384651//1000000000000000", "49046345212513//1000000000000000"),
    (1 // 2, 9 // 10) => ("14703231392491//1000000000000000", "14543193209723//1000000000000000"),
    (1 // 2, 4 // 5) => ("5818228539383//100000000000000", "19500913733443//500000000000000"),
    (1 // 2, 3 // 4) => ("299273701572189//3200000000000000", "15409970128601//320000000000000"),
    (1 // 2, 7 // 10) => ("17901714555361//125000000000000", "23383334994459//500000000000000"),
    (1, 9 // 10) => ("306936966687//31250000000000", "7747834325981//1000000000000000"),
    (1, 4 // 5) => ("1518574925401//40000000000000", "30351991009133//1000000000000000"),
    (1, 7 // 10) => ("46313914166309//500000000000000", "23319419241793//500000000000000"),
    (1, 3 // 5) => ("187037854057329//1000000000000000", "6285782543737//125000000000000"),
    (2, 9 // 10) => ("4465950200533//640000000000000", "1092875977379//160000000000000"),
    (2, 4 // 5) => ("5567455282337//200000000000000", "24784011965101//1000000000000000"),
    (2, 7 // 10) => ("13852853555741//200000000000000", "7738027659209//200000000000000"),
    (2, 3 // 5) => ("67749351271423//500000000000000", "61527783866469//1000000000000000"),
)

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    model = dimer_model(p.λ, p.δ)
    path = point_path(ROOT, p.λ, p.δ)
    seed = seed_bounds(model, p.n0, p.β0)
    caps = get(REPLAY_CAPS, (p.λ, p.δ), nothing)
    if caps !== nothing
        eps_s, eps_t = parse.(Rational{BigInt}, caps)
        seed.eps_s <= eps_s && seed.eps_t <= eps_t ||
            error("fresh spectral enclosures exceed the stored replay caps for $(p.λ), $(p.δ)")
        seed = merge(seed, (; eps_s, eps_t))
    end
    seconds = @elapsed cert = certify_point(path, model; n0 = p.n0, β0 = p.β0, seed,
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
