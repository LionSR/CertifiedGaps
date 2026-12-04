# Produce the core-format certificates of the dimerized spin-1 ring.
#
# * `POINTS` (complete-spectrum seeds): `GapCertificates.certify_point` verifies the exact
#   reflected RP identity, encloses the complete spectra of the rings of n₀ and 2n₀ cells
#   (charge sectors ±q paired by the spin flip, real momentum blocks by the lattice reflection),
#   bounds the seed defects at the point's (n₀, β₀), runs the exact rational doubling chain and
#   writes results/certificate_d<d>.json. The odd seed n₀ = 3 of δ = 7/10 is passed with the
#   `positive_transfer` reference (X_β = K K* ≥ 0, METHOD.md).
# * `RITZ_POINTS` (coupled seeds, n₀ = 3 at δ = 9/10 and 4/5): the complete verified spectrum of the
#   3-cell ring and rigorous Rayleigh–Ritz bounds on the low levels of the 6-cell ring
#   (results/partial_d<d>_L6.json), combined by `coupled_seed_bounds` (with the same
#   `positive_transfer` reference); results/certificate_d<d>_n3.json, which also stores the
#   verified gap of the 2-cell ring (`finite_bridge`).
#
# Usage:
#     julia --project=code/julia code/models/spin1_dimerized/certify.jl 9           # complete
#     julia --project=code/julia code/models/spin1_dimerized/certify.jl 7           # 6-cell ring
#     julia --project=code/julia code/models/spin1_dimerized/certify.jl 9 --ritz    # coupled
#         [--reuse-partial]
# Without a δ every point of `POINTS` (or with `--ritz` of `RITZ_POINTS`) is certified.
# `--reuse-partial` reads the stored Ritz bounds instead of recomputing them.
include(joinpath(@__DIR__, "src", "DimerizedCertificate.jl"))
using .DimerizedCertificate, Printf
using CertifiedGaps.ExactArithmetic: parse_rational
const D = DimerizedCertificate

function report(cert)
    s = cert["seed"]
    @printf("delta=%s n0=%s beta0=%s eps_s=%.12g eps_t=%.12g gap > %s (interval %.10g) %.1fs\n",
        cert["params"]["delta"], s["n0"], s["beta0"], Float64(parse_rational(s["eps_s"])),
        Float64(parse_rational(s["eps_t"])), cert["gap_lower_bound_decimal"],
        cert["interval_bound_decimal"], cert["metadata"]["config"]["seconds"])
end

if abspath(PROGRAM_FILE) == @__FILE__
    ritz = "--ritz" in ARGS
    args = filter(a -> !startswith(a, "--"), ARGS)
    points = ritz ? D.RITZ_POINTS : D.POINTS
    deltas = isempty(args) ? sort(collect(keys(points)); rev = true) :
             [parse(Int, a) // 10 for a in args]
    for δ in deltas
        report(ritz ? D.certify_ritz(δ; reuse = "--reuse-partial" in ARGS, progress = true) :
               D.certify(δ; progress = true))
    end
end
