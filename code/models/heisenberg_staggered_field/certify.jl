# Certifies the staggered-field points with the shared core:
#   * `SEEDS` (complete-spectrum seeds at n₀ = 8): `GapCertificates.certify_point` on the
#     one-site rotated-frame model with two-site U(1) cell blocking `BLOCKING`;
#     results/certificate_<h>.json and results/summary.json.
#   * `RITZ_POINTS` (coupled seeds at n₀ = 12): complete verified 12-site spectrum and rigorous
#     Rayleigh–Ritz upper bounds on the low levels of the 24-site ring (core `RitzBounds`,
#     complex Hermitian momentum blocks in `RITZ_CHARGES`), combined by `coupled_seed_bounds`
#     with `BLOCKING`; results/certificate_<h>_n12.json, results/partial_<h>_L24.json, and
#     results/ritz_summary.json. Verified 8- and 10-site gaps bridge L ∈ {8, 10} so every
#     certificate covers every even L ≥ 8 sites.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_staggered_field/certify.jl [h] [--complete | --ritz]
#         [--reuse-partial]
include(joinpath(@__DIR__, "src", "common.jl"))
include(joinpath(@__DIR__, "src", "RitzSeeds.jl"))
using .RitzSeeds
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: write_partial_spectrum, read_partial_spectrum
BLAS.set_num_threads(1)

args = filter(a -> !startswith(a, "--"), ARGS)
selected(h) = isempty(args) || h == parse_rational(only(args))
complete = filter(selected, "--ritz" in ARGS ? RationalBig[] : FIELDS)
coupled = filter(p -> selected(p.h), "--complete" in ARGS ? Any[] : RITZ_POINTS)
isempty(complete) && isempty(coupled) &&
    error("no point selected; see FIELDS and RitzSeeds.RITZ_POINTS")

# Small upward padding on the 10⁻¹⁵ grid so cross-platform LAPACK / Lanczos replays stay below
# the stored defects (a valid weakening).
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

for h in complete
    seconds = @elapsed cert = certify_point(certificate_path(h), site_model(h); point(h)...)
    println("CERTIFIED (n0=8) h=$h gap > $(cert["gap_lower_bound_decimal"]) ",
        "(interval $(cert["interval_bound_decimal"]), $(round(seconds; digits = 1)) s)")
    flush(stdout)
end
if !isempty(complete) && all(h -> isfile(certificate_path(h)), FIELDS)
    write_result(joinpath(ROOT, "results", "summary.json"), Dict(
        "description" =>
            "Seeds and gap bounds of results/certificate_<h>.json; every even L >= 8 sites",
        "points" => [certificate_row(read_result(certificate_path(h), Dict{String,Any}))
                     for h in FIELDS]))
end

for p in coupled
    model, cm = site_model(p.h), blocked_model(p.h)
    path = ritz_certificate_path(p.h)
    partial = partial_spectrum_path(p.h)
    reuse = "--reuse-partial" in ARGS && isfile(partial)
    seconds = @elapsed begin
        small = verified_ring_spectrum(cm, p.n0 ÷ BLOCKING.cell)
        large = reuse ? read_partial_spectrum(partial) : doubled_ring_bounds(p.h; progress = true)
    end
    reuse || write_partial_spectrum(partial, large)
    seed = coupled_seed_bounds(model, p.n0, p.β0; blocking = BLOCKING, small, large)
    seed = merge(seed, (; eps_s = padded(seed.eps_s), eps_t = padded(seed.eps_t)))
    bridge = finite_bridge(p.h)
    cert = certify_point(path, model; n0 = p.n0, β0 = p.β0, params = Dict("h" => p.h),
        model_dir = ROOT, sources = SOURCES, rp = site_rp(p.h), blocking = BLOCKING, seed,
        record = Dict{String,Any}("spectra_seconds" => seconds, "partial_spectrum" => Dict(
            "path" => basename(partial), "sha256" => sha256_file(partial), "reused" => reuse),
            "defect_padding" => string(PAD), "finite_bridge" => bridge))
    bound = max(parse_rational(cert["gap_lower_bound"]),
        RationalBig(cert["interval_bound_decimal"]))
    all(b -> parse_rational(b["gap_lower"]) >= bound, bridge) ||
        error("h = $(p.h): a bridged ring has a gap below the certified bound")
    println("CERTIFIED (n0=$(p.n0)) h=$(p.h) β0=$(p.β0) gap > $(cert["gap_lower_bound_decimal"]) ",
        "(interval $(cert["interval_bound_decimal"]), $(round(seconds; digits = 1)) s)")
    flush(stdout)
end
if !isempty(coupled) && all(p -> isfile(ritz_certificate_path(p.h)), RITZ_POINTS)
    write_result(joinpath(ROOT, "results", "ritz_summary.json"), Dict(
        "description" =>
            "Coupled n0 = 12 seeds and gap bounds of results/certificate_<h>_n12.json; " *
            "every even L >= 8 sites via verified L = 8, 10 finite bridge",
        "points" => [certificate_row(read_result(ritz_certificate_path(p.h), Dict{String,Any}))
                     for p in RITZ_POINTS]))
end
