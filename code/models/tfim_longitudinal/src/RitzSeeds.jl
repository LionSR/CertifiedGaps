# Coupled seeds at n₀ = 10 sites (20-site doubled ring): complete verified 10-site spectrum
# and rigorous Rayleigh–Ritz upper bounds on the 8 lowest levels of all 11 real symmetric
# momentum blocks of the 20-site ring (core `RitzBounds`), combined by `coupled_seed_bounds`.
# Points with L0 = 6 also bridge L ∈ {6, 8} via verified spectral gaps.
module RitzSeeds

using CertifiedGaps.RitzBounds: partial_ring_spectrum
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure
using ..LongitudinalCertificate: ROOT, longitudinal, tag

export RITZ_N0, RITZ_LEVELS, RITZ_POINTS, bridge_lengths, doubled_ring_bounds, finite_bridge,
    ritz_certificate_path, partial_spectrum_path

"Seed length (sites) of the coupled seeds; the doubled ring has 2n₀ = 20 sites."
const RITZ_N0 = 10

"Number of low levels bounded per real symmetric momentum block of the 20-site ring."
const RITZ_LEVELS = 8

include("ritz_points.jl")

"Even site lengths below n₀ bridged for a point with threshold L0 (empty when L0 == n₀)."
bridge_lengths(L0::Integer, n0::Integer = RITZ_N0) = collect(L0:2:(n0-2))

"""
    doubled_ring_bounds(g, h; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh–Ritz upper bounds on the `RITZ_LEVELS` lowest levels of every real symmetric
momentum block of the 20-site longitudinal-field TFIM ring at `(g, h)`.
"""
doubled_ring_bounds(g, h; progress = false) = partial_ring_spectrum(longitudinal(g, h), 2RITZ_N0;
    howmany = RITZ_LEVELS, dense_max = 1000, tol = 1e-8, krylovdim = 32, progress)

"""
    finite_bridge(g, h, L0) -> Vector{Dict}

For every L in `bridge_lengths(L0)`, exact rational bounds `gap_lower` ≤ E₁ − E₀ ≤ `gap_upper`
on the gap of the L-site ring at `(g, h)` from its complete verified spectrum.
"""
function finite_bridge(g, h, L0::Integer)
    m = longitudinal(g, h)
    map(bridge_lengths(L0)) do L
        lo, hi = spectral_gap_enclosure(verified_ring_spectrum(m, L))
        grid = big(10)^15
        lo, hi = floor(BigInt, lo * grid) // grid, ceil(BigInt, hi * grid) // grid
        Dict{String,Any}("L" => L, "gap_lower" => string(lo), "gap_upper" => string(hi),
            "gap_lower_decimal" => Float64(lo, RoundDown))
    end
end

"Certificate file of the coupled n₀ = 10 seed at `(g, h)` (gzip-compressed JSON)."
ritz_certificate_path(g, h) = joinpath(ROOT, "results", "certificate_$(tag(g, h))_n10.json.gz")

"Stored Rayleigh–Ritz upper bounds of the 20-site ring at `(g, h)` (gzip-compressed JSON)."
partial_spectrum_path(g, h) = joinpath(ROOT, "results", "partial_$(tag(g, h))_L20.json.gz")

end
