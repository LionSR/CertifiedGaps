# Certified parameter points for the spin-1 BLBQ chain with single-ion anisotropy (n₀ = 6 Ritz).
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:lambda, :D, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}
const POINTS = PointSpec[
    # Haldane BLBQ regime (λ = 1/4, tan θ = -1/4)
    (lambda = 1 // 4, D = 6 // 1, n0 = 6, β0 = 11 // 8),
    (lambda = 1 // 4, D = 5 // 1, n0 = 6, β0 = 25 // 16),
    (lambda = 1 // 4, D = 9 // 2, n0 = 6, β0 = 27 // 16),
    (lambda = 1 // 4, D = 4 // 1, n0 = 6, β0 = 31 // 16),
    # Moderate biquadratic regime (λ = 1/2, tan θ = -1/2)
    (lambda = 1 // 2, D = 6 // 1, n0 = 6, β0 = 19 // 16),
    (lambda = 1 // 2, D = 5 // 1, n0 = 6, β0 = 21 // 16),
    (lambda = 1 // 2, D = 9 // 2, n0 = 6, β0 = 23 // 16),
    (lambda = 1 // 2, D = 17 // 4, n0 = 6, β0 = 3 // 2),
    # Takhtajan-Babujian critical coupling (λ = 1, θ = -π/4)
    (lambda = 1 // 1, D = 7 // 1, n0 = 6, β0 = 7 // 8),
    (lambda = 1 // 1, D = 6 // 1, n0 = 6, β0 = 15 // 16),
    (lambda = 1 // 1, D = 5 // 1, n0 = 6, β0 = 17 // 16),
    (lambda = 1 // 1, D = 9 // 2, n0 = 6, β0 = 9 // 8),
    # Dimerized BLBQ regime (λ = 2, tan θ = -2)
    (lambda = 2 // 1, D = 8 // 1, n0 = 6, β0 = 5 // 8),
    (lambda = 2 // 1, D = 7 // 1, n0 = 6, β0 = 5 // 8),
    (lambda = 2 // 1, D = 6 // 1, n0 = 6, β0 = 11 // 16),
    (lambda = 2 // 1, D = 11 // 2, n0 = 6, β0 = 3 // 4),
]
