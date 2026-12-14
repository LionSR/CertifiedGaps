# Coupled n₀ = 6 Ritz gap certificates for the spin-1 BLBQ chain with single-ion anisotropy.
#
# For every point in `SpinOneBLBQLargeD.POINTS`, verifies the exact 10-factor Cartesian RP
# identity (zero shift, F = I₃), computes the complete verified 6-site spectrum and rigorous
# 12-site Rayleigh-Ritz bounds (12 levels per block across all 28 real symmetry blocks), and
# writes `results/partial_spectrum_*.json` and `results/certificate_*.json` via
# `GapCertificates.certify_point`, certifying a unique ground state and uniform spectral gap for
# every even L ≥ 6 sites.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_largeD/certify.jl [lambda D]
include(joinpath(@__DIR__, "src", "SpinOneBLBQLargeD.jl"))
using .SpinOneBLBQLargeD, CertifiedGaps.GapCertificates, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds: write_partial_spectrum
using CertifiedGaps.Results: sha256_file
using CertifiedGaps.RingModels: verify_rp
using IntervalArithmetic, KrylovKit, LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 2 || error("pass either no args or lambda D")
selected(p) = isempty(pos) ||
    (p.lambda == parse(Rational{Int}, pos[1]) && p.D == parse(Rational{Int}, pos[2]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see SpinOneBLBQLargeD.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    model = blbq_largeD_model(p.lambda, p.D)
    rp = blbq_largeD_rp(model, p.lambda)
    verify_rp(model, rp) || error("exact Cartesian RP failed at (lambda=$(p.lambda), D=$(p.D))")

    path = point_path(ROOT, p.lambda, p.D)
    ppath = partial_spectrum_path(ROOT, p.lambda, p.D)
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, p.n0)
        large = doubled_ring_bounds(p.lambda, p.D)
        write_partial_spectrum(ppath, large)
        seed = padded_seed(coupled_seed_bounds(model, p.n0, p.β0; small, large))
        route = Dict{String,Any}(
            "method" => "coupling identity: complete verified 6-site spectrum, " *
                "Rayleigh-Ritz lower bounds on Z of the 12-site ring (all 28 real blocks)",
            "partial_spectrum_file" => "results/" * basename(ppath),
            "partial_spectrum_sha256" => sha256_file(ppath),
            "levels_per_block" => RITZ_LEVELS,
            "padding" => "defects raised by 1e-8 and rounded up to 1e-8",
        )
        cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
            params = (; lambda = p.lambda, D = p.D), model_dir = ROOT, sources = SOURCES,
            packages = (IntervalArithmetic, KrylovKit), rp, seed,
            record = Dict{String,Any}("coupled_seed" => route))
    end
    row = certificate_row(cert)
    println(basename(path), ": (lambda, D) = ($(p.lambda), $(p.D)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
