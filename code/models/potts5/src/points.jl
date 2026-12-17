# Certified parameter points for the 5-state quantum Potts chain (coupled n₀ = 4 Ritz seeds).
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{(:g, :n0, :β0), Tuple{Rational{Int}, Int, Rational{Int}}}
const POINTS = PointSpec[
    (g = 4 // 1, n0 = 4, β0 = 1 // 2),
    (g = 7 // 2, n0 = 4, β0 = 9 // 16),
    (g = 3 // 1, n0 = 4, β0 = 5 // 8),
    (g = 5 // 2, n0 = 4, β0 = 23 // 32),
    (g = 9 // 4, n0 = 4, β0 = 25 // 32),
    (g = 2 // 1, n0 = 4, β0 = 29 // 32),
]
