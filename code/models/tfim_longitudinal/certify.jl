# Produce the per-point certificates of `tfim_longitudinal`:
#   * `LongitudinalCertificate.points()` (complete-spectrum seeds at n₀ = 6):
#     results/certificate_g<g>_h<h>.json.gz and results/seeds.json.
#   * `RitzSeeds.RITZ_POINTS` (coupled seeds at n₀ = 10, 20-site Ritz lower bounds on Z₂₀):
#     results/certificate_g<g>_h<h>_n10.json.gz, results/partial_g<g>_h<h>_L20.json.gz, and
#     results/ritz_summary.json.
#
# Usage:
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/tfim_longitudinal/certify.jl [--complete | --ritz] [--reuse-partial]
#         [indices...]
include(joinpath(@__DIR__, "src", "LongitudinalCertificate.jl"))
include(joinpath(@__DIR__, "src", "RitzSeeds.jl"))
using .LongitudinalCertificate, .RitzSeeds, Printf, LinearAlgebra
using CertifiedGaps.GapCertificates: coupled_seed_bounds, certify_point, certificate_row
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: write_partial_spectrum, read_partial_spectrum
using CertifiedGaps.Results: read_result, write_result, sha256_file
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational
const C = LongitudinalCertificate
BLAS.set_num_threads(1)

flags = Set(filter(a -> startswith(a, "--"), ARGS))
idxs = parse.(Int, filter(a -> !startswith(a, "--"), ARGS))
run_complete = !("--ritz" in flags)
run_ritz = !("--complete" in flags)
reuse = "--reuse-partial" in flags

if run_complete
    pts = isempty(idxs) ? C.points() : C.points()[idxs]
    for (g, h) in pts
        seconds = @elapsed cert = C.certify(g, h)
        s = cert["seed"]
        @printf("g=%s h=%s (n0=6) beta0=%s eps_s=%.6g eps_t=%.6g gap > %s (interval %.6g) %.1fs\n",
            g, h, s["beta0"], Float64(parse_rational(s["eps_s"])),
            Float64(parse_rational(s["eps_t"])), cert["gap_lower_bound_decimal"],
            cert["interval_bound_decimal"], seconds)
        flush(stdout)
    end
    length(C.result_paths()) == length(C.points()) && C.write_seed_table()
end

# Upward padding on the 10⁻¹⁵ grid so cross-platform replays stay strictly below stored defects.
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

if run_ritz
    rpts = isempty(idxs) ? RITZ_POINTS : RITZ_POINTS[idxs]
    for p in rpts
        model = C.longitudinal(p.g, p.h)
        path = ritz_certificate_path(p.g, p.h)
        partial = partial_spectrum_path(p.g, p.h)
        reused = reuse && isfile(partial)
        seconds = @elapsed begin
            small = verified_ring_spectrum(model, p.n0)
            large = reused ? read_partial_spectrum(partial) :
                    doubled_ring_bounds(p.g, p.h; progress = false)
        end
        reused || write_partial_spectrum(partial, large)
        seed = coupled_seed_bounds(model, p.n0, p.β0; small, large)
        seed = merge(seed, (; eps_s = padded(seed.eps_s), eps_t = padded(seed.eps_t)))
        bridge = finite_bridge(p.g, p.h, p.L0)
        cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
            params = Dict("g" => p.g, "h" => p.h), model_dir = C.ROOT, sources = C.SOURCES,
            rp = C.rp(model), seed,
            record = Dict{String,Any}("spectra_seconds" => seconds, "partial_spectrum" => Dict(
                "path" => basename(partial), "sha256" => sha256_file(partial), "reused" => reused),
                "defect_padding" => string(PAD), "finite_bridge" => bridge))
        bound = max(parse_rational(cert["gap_lower_bound"]),
            RationalBig(cert["interval_bound_decimal"]))
        all(b -> parse_rational(b["gap_lower"]) >= bound, bridge) ||
            error("g=$(p.g) h=$(p.h): a bridged ring has a gap below the certified bound")
        @printf("g=%s h=%s (n0=%d, L0=%d) beta0=%s gap > %s (interval %.9g) %.1fs\n",
            p.g, p.h, p.n0, p.L0, p.β0, cert["gap_lower_bound_decimal"],
            cert["interval_bound_decimal"], seconds)
        flush(stdout)
    end
    if all(p -> isfile(ritz_certificate_path(p.g, p.h)), RITZ_POINTS)
        write_result(joinpath(C.ROOT, "results", "ritz_summary.json"), Dict(
            "description" =>
                "Coupled n0 = 10 seeds and gap bounds of results/certificate_g*_h*_n10.json.gz",
            "points" => [certificate_row(read_result(ritz_certificate_path(p.g, p.h),
                Dict{String,Any})) for p in RITZ_POINTS]))
    end
end
