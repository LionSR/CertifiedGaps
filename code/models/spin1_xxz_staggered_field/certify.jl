# Core coupled-seed gap certificates for the spin-1 XXZ chain in a staggered field.
#
# For every point in `SpinOneXXZStaggered.POINTS`, verifies the exact sublattice π-rotation frame
# equivalence and rotated-frame RP identity (F = I₃, zero shift), computes the complete verified
# 6-site spectrum and rigorous 12-site Rayleigh-Ritz upper bounds (`partial_D*_h*_L12.json`), and
# certifies a unique ground state and uniform spectral gap for every even L ≥ 6 sites.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_xxz_staggered_field/certify.jl [Δ h] [--reuse-partial]
include(joinpath(@__DIR__, "src", "SpinOneXXZStaggered.jl"))
using .SpinOneXXZStaggered, CertifiedGaps.GapCertificates
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: write_partial_spectrum, read_partial_spectrum
using CertifiedGaps.Results: sha256_file
using LinearAlgebra

BLAS.set_num_threads(1)
const ROOT = @__DIR__

pos = filter(a -> !startswith(a, "--"), ARGS)
isempty(pos) || length(pos) == 2 || error("pass either no args or Δ h")
selected(p) = isempty(pos) ||
    (p.Δ == parse(Rational{Int}, pos[1]) && p.h == parse(Rational{Int}, pos[2]))
pts = filter(selected, POINTS)
isempty(pts) && error("no point selected; see SpinOneXXZStaggered.POINTS")

decimal(x) = Float64(parse(Rational{BigInt}, x))

for p in pts
    frame_identity(p.Δ, p.h) || error("sublattice frame identity failed at (Δ=$(p.Δ), h=$(p.h))")
    model = rotated_model(p.Δ, p.h)
    path = point_path(ROOT, p.Δ, p.h)
    partial = partial_spectrum_path(ROOT, p.Δ, p.h)
    reuse = "--reuse-partial" in ARGS && isfile(partial)
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, p.n0)
        large = reuse ? read_partial_spectrum(partial) : doubled_ring_bounds(p.Δ, p.h)
    end
    reuse || write_partial_spectrum(partial, large)
    seed = coupled_seed_bounds(model, p.n0, p.β0; small, large)
    seed = merge(seed, (; eps_s = padded(seed.eps_s), eps_t = padded(seed.eps_t)))
    cert = certify_point(path, model; n0 = p.n0, β0 = p.β0,
        params = (; Delta = p.Δ, h = p.h),
        model_dir = ROOT, sources = SOURCES, rp = rotated_rp(model, p.Δ), seed,
        record = Dict{String,Any}(
            "spectra_seconds" => seconds,
            "partial_spectrum" => Dict(
                "path" => basename(partial),
                "sha256" => sha256_file(partial),
                "reused" => reuse,
            ),
            "defect_padding" => string(PAD),
        ))
    row = certificate_row(cert)
    println(basename(path), ": (Δ, h) = ($(p.Δ), $(p.h)), ",
        "(n0, β0) = ($(p.n0), $(p.β0)), ",
        "εₛ ≤ $(decimal(row["eps_s"])), εₜ ≤ $(decimal(row["eps_t"])), ",
        "gap > $(row["gap_lower_bound_decimal"]), ",
        "interval bound $(row["interval_bound_decimal"]), ",
        "$(round(seconds; digits = 1)) s")
    flush(stdout)
end
