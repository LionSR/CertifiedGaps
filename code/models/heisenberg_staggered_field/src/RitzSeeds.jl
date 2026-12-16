# Coupled seeds at n₀ = 12 sites (6 two-site cells): the complete verified spectrum of the
# 12-site ring and rigorous Rayleigh–Ritz upper bounds on the low levels of the 24-site ring
# (12 two-site cells) in the U(1) cell-charge sectors |q| ≤ 1, via core `RitzBounds` (complex
# Hermitian blocks at 0 < k < π). Verified gaps of the 8- and 10-site rings bridge L ∈ {8, 10},
# so every coupled certificate covers every even L ≥ 8 sites.
module RitzSeeds

using CertifiedGaps.RingModels: cell_model
using CertifiedGaps.RitzBounds: partial_ring_spectrum
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure
import ..ROOT, ..BLOCKING, ..tag, ..site_model

export RITZ_N0, RITZ_CHARGES, RITZ_POINTS, BRIDGE_LENGTHS, ritz_levels, blocked_model,
    doubled_ring_bounds, finite_bridge, ritz_certificate_path, partial_spectrum_path

"Seed length (sites) of the coupled seeds; the doubled ring has 2n₀ = 24 sites (12 cells)."
const RITZ_N0 = 12

"Two-site U(1) cell charges bounded on the 24-site ring (|q| = 2 shifts bounds by < 2e-5)."
const RITZ_CHARGES = -1:1

"Levels bounded per 24-site block: 8 in q = 0 (ground state + two-magnon) and 4 in q = ±1."
ritz_levels(label) = label["charge"] == 0 ? 8 : 4

"Even site lengths below n₀ = 12 bridged by verified gaps so certificates cover even L ≥ 8."
const BRIDGE_LENGTHS = 8:2:(RITZ_N0-2)

include("ritz_points.jl")

"Two-site blocked cell model corresponding to `BLOCKING`."
blocked_model(h) = cell_model(site_model(h), BLOCKING.cell; charge = BLOCKING.charge,
    modulus = BLOCKING.modulus)

"""
    doubled_ring_bounds(h; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh–Ritz upper bounds on the low levels of every (charge, momentum) block of the
24-site ring (12 two-site cells) at staggered field h in `RITZ_CHARGES`, with deterministic
Lanczos start vectors turned into bounds by core `RitzBounds`.
"""
doubled_ring_bounds(h; progress = false) = partial_ring_spectrum(blocked_model(h),
    (2RITZ_N0) ÷ BLOCKING.cell; howmany = ritz_levels, charges = RITZ_CHARGES, dense_max = 1000,
    tol = 1e-8, krylovdim = 32, progress)

"""
    finite_bridge(h) -> Vector{Dict}

For every L in `BRIDGE_LENGTHS`, exact rational bounds `gap_lower` ≤ E₁ − E₀ ≤ `gap_upper` on
the gap of the L-site ring at field h from its complete verified blocked spectrum.
"""
function finite_bridge(h)
    cm = blocked_model(h)
    map(BRIDGE_LENGTHS) do L
        lo, hi = spectral_gap_enclosure(verified_ring_spectrum(cm, L ÷ BLOCKING.cell))
        grid = big(10)^15
        lo, hi = floor(BigInt, lo * grid) // grid, ceil(BigInt, hi * grid) // grid
        Dict{String,Any}("L" => L, "gap_lower" => string(lo), "gap_upper" => string(hi),
            "gap_lower_decimal" => Float64(lo, RoundDown))
    end
end

"Certificate file of the coupled n₀ = 12 seed at field h."
ritz_certificate_path(h) = joinpath(ROOT, "results", "certificate_$(tag(h))_n12.json")

"Stored Rayleigh–Ritz upper bounds of the 24-site ring at field h."
partial_spectrum_path(h) = joinpath(ROOT, "results", "partial_$(tag(h))_L24.json")

end
