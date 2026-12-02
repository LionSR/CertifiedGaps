# Certified parameter points for the quantum Ashkin-Teller chain (complete n₀ = 4 seeds).
# Outside AshkinTeller.SOURCES so adding a point does not invalidate existing certificates.
const POINTS = [
    # λ = 1 (4-state quantum Potts chain)
    (λ = 1 // 1, g = 3 // 1, n0 = 4, β0 = 3 // 4),
    (λ = 1 // 1, g = 5 // 2, n0 = 4, β0 = 7 // 8),
    (λ = 1 // 1, g = 2 // 1, n0 = 4, β0 = 17 // 16),
    (λ = 1 // 1, g = 7 // 4, n0 = 4, β0 = 21 // 16),
    # λ = 1/2
    (λ = 1 // 2, g = 3 // 1, n0 = 4, β0 = 15 // 16),
    (λ = 1 // 2, g = 5 // 2, n0 = 4, β0 = 35 // 32),
    (λ = 1 // 2, g = 2 // 1, n0 = 4, β0 = 11 // 8),
    # λ = 1/4
    (λ = 1 // 4, g = 3 // 1, n0 = 4, β0 = 35 // 32),
    (λ = 1 // 4, g = 5 // 2, n0 = 4, β0 = 41 // 32),
    (λ = 1 // 4, g = 2 // 1, n0 = 4, β0 = 27 // 16),
]
