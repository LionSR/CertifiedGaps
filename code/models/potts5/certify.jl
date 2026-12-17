# Coupled n₀ = 4 Ritz gap certificates for the 5-state quantum Potts chain.
#
# For every point in `Potts5.POINTS`, verifies the exact cyclotomic ℚ(ω₅) DFT equivalence and
# both physical and dual exact RP identities, computes the complete verified 4-site spectrum and
# rigorous 8-site Rayleigh-Ritz bounds (12 levels per block across all 20 real symmetry blocks),
# and writes `results/partial_spectrum_g*.json` and `results/certificate_g*.json` via
# `GapCertificates.certify_point`, certifying a unique ground state and uniform spectral gap for
# every even L ≥ 4 sites.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/certify.jl [g]
include(joinpath(@__DIR__, "src", "Potts5.jl"))
using .Potts5, CertifiedGaps.GapCertificates, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds: write_partial_spectrum
using CertifiedGaps.Results: sha256_file
using CertifiedGaps.RingModels: verify_rp
using IntervalArithmetic, KrylovKit, LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 1 || error("pass either no args or g")
selected(p) = isempty(pos) || (p.g == parse(Rational{Int}, pos[1]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see Potts5.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    dft_frame_identity(p.g) || error("exact Q(omega_5) DFT frame identity failed at g = $(p.g)")
    verify_rp(physical_model(p.g), physical_rp(p.g)) || error("physical RP failed at g = $(p.g)")
    model = dual_model(p.g)
    rp = dual_rp(model)
    verify_rp(model, rp) || error("dual RP failed at g = $(p.g)")

    path = point_path(ROOT, p.g)
    ppath = partial_spectrum_path(ROOT, p.g)
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, p.n0)
        large = doubled_ring_bounds(p.g)
        write_partial_spectrum(ppath, large)
        seed = padded_seed(coupled_seed_bounds(model, p.n0, p.β0; small, large))
        route = Dict{String,Any}(
            "method" => "coupling identity: complete verified 4-site spectrum, " *
                "Rayleigh-Ritz lower bounds on Z of the 8-site ring (all 20 real blocks)",
            "partial_spectrum_file" => "results/" * basename(ppath),
            "partial_spectrum_sha256" => sha256_file(ppath),
            "levels_per_block" => RITZ_LEVELS,
            "padding" => "defects raised by 1e-8 and rounded up to 1e-8",
        )
        cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
            params = (; g = p.g), model_dir = ROOT, sources = SOURCES,
            packages = (IntervalArithmetic, KrylovKit), rp, seed,
            record = Dict{String,Any}("coupled_seed" => route))
    end
    row = certificate_row(cert)
    println(basename(path), ": g = $(p.g), (n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
