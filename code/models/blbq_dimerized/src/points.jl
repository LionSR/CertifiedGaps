# Certified parameter points for the dimerized spin-1 bilinear-biquadratic chain.
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:λ, :δ, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}

const POINTS = PointSpec[
    # Haldane regime λ = 1/4 (δ = 7/10 fails at n₀ = 2)
    (λ = 1 // 4, δ = 9 // 10, n0 = 2, β0 = 17 // 8),
    (λ = 1 // 4, δ = 4 // 5,  n0 = 2, β0 = 2 // 1),
    (λ = 1 // 4, δ = 3 // 4,  n0 = 2, β0 = 33 // 16),
    # Haldane regime λ = 1/2 (δ = 13/20 fails at n₀ = 2)
    (λ = 1 // 2, δ = 9 // 10, n0 = 2, β0 = 25 // 16),
    (λ = 1 // 2, δ = 4 // 5,  n0 = 2, β0 = 23 // 16),
    (λ = 1 // 2, δ = 3 // 4,  n0 = 2, β0 = 23 // 16),
    (λ = 1 // 2, δ = 7 // 10, n0 = 2, β0 = 3 // 2),
    # Takhtajan-Babujian critical point λ = 1 (θ = -π/4; δ = 11/20 fails at n₀ = 2)
    (λ = 1 // 1, δ = 9 // 10, n0 = 2, β0 = 17 // 16),
    (λ = 1 // 1, δ = 4 // 5,  n0 = 2, β0 = 15 // 16),
    (λ = 1 // 1, δ = 7 // 10, n0 = 2, β0 = 15 // 16),
    (λ = 1 // 1, δ = 3 // 5,  n0 = 2, β0 = 1 // 1),
    # Spontaneously dimerized regime λ = 2 (δ = 11/20 fails at n₀ = 2)
    (λ = 2 // 1, δ = 9 // 10, n0 = 2, β0 = 5 // 8),
    (λ = 2 // 1, δ = 4 // 5,  n0 = 2, β0 = 9 // 16),
    (λ = 2 // 1, δ = 7 // 10, n0 = 2, β0 = 9 // 16),
    (λ = 2 // 1, δ = 3 // 5,  n0 = 2, β0 = 9 // 16),
]
