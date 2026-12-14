# Certified parameter points for the frustrated two-leg transverse-field Ising ladder.
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:Jx, :g, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}

const POINTS = PointSpec[
    # Maximally frustrated rank-1 RP boundary J_× = -1 (g = 3 fails at n₀ = 4)
    (Jx = -1 // 1, g = 5 // 1,  n0 = 4, β0 = 3 // 4),
    (Jx = -1 // 1, g = 4 // 1,  n0 = 4, β0 = 15 // 16),
    (Jx = -1 // 1, g = 7 // 2,  n0 = 4, β0 = 9 // 8),
    (Jx = -1 // 1, g = 13 // 4, n0 = 4, β0 = 5 // 4),
    # Strongly frustrated J_× = -1/2 (g = 2 fails at n₀ = 4)
    (Jx = -1 // 2, g = 4 // 1,  n0 = 4, β0 = 1 // 1),
    (Jx = -1 // 2, g = 3 // 1,  n0 = 4, β0 = 21 // 16),
    (Jx = -1 // 2, g = 5 // 2,  n0 = 4, β0 = 25 // 16),
    (Jx = -1 // 2, g = 9 // 4,  n0 = 4, β0 = 29 // 16),
    # Weakly frustrated J_× = -1/4 (asymmetric boundary at g = 9/4)
    (Jx = -1 // 4, g = 4 // 1,  n0 = 4, β0 = 17 // 16),
    (Jx = -1 // 4, g = 3 // 1,  n0 = 4, β0 = 11 // 8),
    (Jx = -1 // 4, g = 5 // 2,  n0 = 4, β0 = 7 // 4),
    (Jx = -1 // 4, g = 9 // 4,  n0 = 4, β0 = 17 // 8),
    # Reinforcing diagonal J_× = +1/2 (g = 15/4 fails at n₀ = 4)
    (Jx = 1 // 2,  g = 5 // 1,  n0 = 4, β0 = 13 // 16),
    (Jx = 1 // 2,  g = 9 // 2,  n0 = 4, β0 = 15 // 16),
    (Jx = 1 // 2,  g = 4 // 1,  n0 = 4, β0 = 9 // 8),
    # Maximally reinforcing rank-1 RP boundary J_× = +1 (g = 9/2 fails at n₀ = 4)
    (Jx = 1 // 1,  g = 6 // 1,  n0 = 4, β0 = 11 // 16),
    (Jx = 1 // 1,  g = 11 // 2, n0 = 4, β0 = 3 // 4),
    (Jx = 1 // 1,  g = 5 // 1,  n0 = 4, β0 = 15 // 16),
]
