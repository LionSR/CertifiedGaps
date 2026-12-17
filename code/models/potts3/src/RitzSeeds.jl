"""
    RitzSeeds

Coupled half-length seeds for the 3-state quantum Potts chain at n₀ = 6 sites: the complete
verified spectrum of the 6-site ring (core `verified_ring_spectrum`) and rigorous Rayleigh–Ritz
upper bounds on the low levels of every block of the 12-site ring (core
`RitzBounds.partial_ring_spectrum`), combined by `GapCertificates.coupled_seed_bounds`:

    εₛ ≥ 1 − Z₁₂(β₀)⁻ / Z₆(β₀)²,    εₜ ≥ 1 − Z₁₂(2β₀)⁻ / Z₆(β₀)⁴.

Only lower bounds on Z₁₂ are needed, so omitting higher levels only weakens the bound. Every
certificate also stores `finite_bridge` covering L ∈ {2, 4}, extending the bound to every even
L ≥ 2.

The certified points are listed in `src/ritz_points.jl` (`RITZ_POINTS`), outside the hash-pinned
sources (`SOURCES`), so adding a point does not invalidate existing certificates.
"""
module RitzSeeds

using CertifiedGaps.RitzBounds: partial_ring_spectrum
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure
using ..Potts3: potts3

export RITZ_N0, RITZ_POINTS, SOURCES, ritz_levels, doubled_ring_bounds, ritz_point_path,
    partial_spectrum_path, BRIDGE_LENGTHS, finite_bridge

"Seed length (sites) of the coupled seeds; the doubled ring has 2n₀ = 12 sites."
const RITZ_N0 = 6

include("ritz_points.jl")

"""
Model-local sources pinned by every certificate of this directory (`src/ritz_points.jl` is
deliberately not pinned so adding a point leaves existing certificates valid).
"""
const SOURCES = (dirs = (), files = ("src/Potts3.jl", "src/RitzSeeds.jl", "certify.jl",
    "check.jl"))

"Number of low levels bounded per symmetry block of the 12-site ring."
ritz_levels(::Any) = 8

"""
    doubled_ring_bounds(g; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh–Ritz upper bounds on the lowest `ritz_levels` eigenvalues of each of the 14
real symmetric blocks (S₁₂ swap parity × momentum, with ±k merged by lattice reflection) of the
12-site 3-state Potts ring at transverse field g.
"""
doubled_ring_bounds(g; progress = false) = partial_ring_spectrum(potts3(g), 2RITZ_N0;
    howmany = ritz_levels, dense_max = 1000, tol = 1e-8, krylovdim = 36, progress)

"Even ring lengths below n₀ = 6 covered by `finite_bridge`, extending bounds to every even L ≥ 2."
const BRIDGE_LENGTHS = 2:2:(RITZ_N0-2)

"""
    finite_bridge(g) -> Vector{Dict}

Outward-rounded exact rational bounds `gap_lower ≤ E₁ − E₀ ≤ gap_upper` on the spectral gap of
the L-site ring for every L ∈ `BRIDGE_LENGTHS` from its complete verified spectrum.
"""
function finite_bridge(g)
    map(BRIDGE_LENGTHS) do L
        lo, hi = spectral_gap_enclosure(verified_ring_spectrum(potts3(g), L))
        grid = big(10)^15
        lo, hi = floor(BigInt, lo * grid) // grid, ceil(BigInt, hi * grid) // grid
        Dict{String,Any}("L" => L, "gap_lower" => string(lo), "gap_upper" => string(hi),
            "gap_lower_decimal" => Float64(lo, RoundDown))
    end
end

_tag(g) = "g$(numerator(g))_$(denominator(g))"

"Certificate file of the coupled seed at field g (results/certificate_g<num>_<den>_n6.json)."
ritz_point_path(root, g) = joinpath(root, "results", "certificate_$(_tag(g))_n6.json")

"Stored Ritz upper bounds of the 12-site ring at field g (results/partial_g<num>_<den>_L12.json)."
partial_spectrum_path(root, g) = joinpath(root, "results", "partial_$(_tag(g))_L12.json")

end
