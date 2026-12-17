# Certified parameter points for the spin-1/2 XXZ chain in a staggered field (complete n₀ = 8).
# Outside XXZStaggered.SOURCES so adding a point does not invalidate existing certificates.
const POINTS = [
    # Easy-plane (Δ = 1/2)
    (Δ = 1 // 2, h = 1 // 1, n0 = 8, β0 = 49 // 8, L0 = 4),
    (Δ = 1 // 2, h = 1 // 2, n0 = 8, β0 = 55 // 8, L0 = 4),
    # Easy-axis (Δ = 2)
    (Δ = 2 // 1, h = 1 // 1, n0 = 8, β0 = 4 // 1,  L0 = 4),
    (Δ = 2 // 1, h = 1 // 2, n0 = 8, β0 = 33 // 8, L0 = 4),
    (Δ = 2 // 1, h = 1 // 4, n0 = 8, β0 = 35 // 8, L0 = 4),
    (Δ = 2 // 1, h = 1 // 8, n0 = 8, β0 = 5 // 1,  L0 = 4),
    # Strong easy-axis (Δ = 3)
    (Δ = 3 // 1, h = 1 // 2, n0 = 8, β0 = 27 // 8, L0 = 4),
    (Δ = 3 // 1, h = 1 // 8, n0 = 8, β0 = 39 // 8, L0 = 4),
]
