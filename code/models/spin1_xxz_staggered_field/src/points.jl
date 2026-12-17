# Certified parameter points for the spin-1 XXZ chain in a staggered field.
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:Δ, :h, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}

const POINTS = PointSpec[
    # Gapless XY (Δ = 0) + staggered field (h = 3/2 fails at coupled n₀ = 6)
    (Δ = 0 // 1, h = 4 // 1,  n0 = 6, β0 = 9 // 4),
    (Δ = 0 // 1, h = 3 // 1,  n0 = 6, β0 = 5 // 2),
    (Δ = 0 // 1, h = 5 // 2,  n0 = 6, β0 = 23 // 8),
    (Δ = 0 // 1, h = 2 // 1,  n0 = 6, β0 = 7 // 2),
    # Haldane regime (Δ = 1/2) + staggered field (h = 1 fails at coupled n₀ = 6)
    (Δ = 1 // 2, h = 3 // 1,  n0 = 6, β0 = 17 // 8),
    (Δ = 1 // 2, h = 2 // 1,  n0 = 6, β0 = 5 // 2),
    (Δ = 1 // 2, h = 3 // 2,  n0 = 6, β0 = 23 // 8),
    (Δ = 1 // 2, h = 5 // 4,  n0 = 6, β0 = 27 // 8),
    # Ising Néel regime (Δ = 2) + staggered field down to h = 1/16
    (Δ = 2 // 1, h = 1 // 1,  n0 = 6, β0 = 7 // 4),
    (Δ = 2 // 1, h = 1 // 2,  n0 = 6, β0 = 15 // 8),
    (Δ = 2 // 1, h = 1 // 4,  n0 = 6, β0 = 17 // 8),
    (Δ = 2 // 1, h = 1 // 8,  n0 = 6, β0 = 7 // 2),
    (Δ = 2 // 1, h = 1 // 16, n0 = 6, β0 = 55 // 8),
    # Strong Ising Néel regime (Δ = 3) + staggered field down to h = 1/32
    (Δ = 3 // 1, h = 1 // 1,  n0 = 6, β0 = 3 // 2),
    (Δ = 3 // 1, h = 1 // 2,  n0 = 6, β0 = 3 // 2),
    (Δ = 3 // 1, h = 1 // 4,  n0 = 6, β0 = 19 // 8),
    (Δ = 3 // 1, h = 1 // 8,  n0 = 6, β0 = 17 // 4),
    (Δ = 3 // 1, h = 1 // 16, n0 = 6, β0 = 31 // 4),
    (Δ = 3 // 1, h = 1 // 32, n0 = 6, β0 = 12 // 1),
]
