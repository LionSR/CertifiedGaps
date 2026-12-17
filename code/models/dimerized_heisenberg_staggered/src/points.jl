# Certified parameter points for the dimerized spin-1/2 Heisenberg chain in a staggered field.
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:delta, :h, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}
const POINTS = PointSpec[
    # Weak dimerization (δ = 1/10; uncertifiable at h = 0 for n₀ = 4)
    (delta = 1 // 10, h = 1 // 2, n0 = 4, β0 = 11 // 2),
    (delta = 1 // 10, h = 1 // 4, n0 = 4, β0 = 49 // 8),
    # Moderate-weak dimerization (δ = 1/5; uncertifiable at h = 0 for n₀ = 4)
    (delta = 1 // 5, h = 1 // 2, n0 = 4, β0 = 11 // 2),
    (delta = 1 // 5, h = 1 // 4, n0 = 4, β0 = 6 // 1),
    (delta = 1 // 5, h = 3 // 20, n0 = 4, β0 = 53 // 8),
    (delta = 1 // 5, h = 1 // 10, n0 = 4, β0 = 29 // 4),
    # Moderate dimerization (δ = 3/10)
    (delta = 3 // 10, h = 1 // 2, n0 = 4, β0 = 45 // 8),
    (delta = 3 // 10, h = 1 // 4, n0 = 4, β0 = 6 // 1),
    (delta = 3 // 10, h = 1 // 10, n0 = 4, β0 = 51 // 8),
    # Strong dimerization (δ = 1/2)
    (delta = 1 // 2, h = 1 // 2, n0 = 4, β0 = 23 // 4),
    (delta = 1 // 2, h = 1 // 4, n0 = 4, β0 = 6 // 1),
    (delta = 1 // 2, h = 1 // 10, n0 = 4, β0 = 49 // 8),
]
