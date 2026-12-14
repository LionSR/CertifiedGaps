# Certified parameter points for the frustrated two-leg spin-1/2 XXZ ladder.
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:Jx, :Δ, :Jperp, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Rational{Int}, Int, Rational{Int}},
}

const POINTS = PointSpec[
    # Strongly frustrated non-integrable coupling J_× = 1/2 across Δ ∈ {0, 1/2, 2, 3}
    (Jx = 1 // 2, Δ = 0 // 1, Jperp = 4 // 1, n0 = 4, β0 = 4 // 1),
    (Jx = 1 // 2, Δ = 0 // 1, Jperp = 3 // 1, n0 = 4, β0 = 5 // 1),
    (Jx = 1 // 2, Δ = 0 // 1, Jperp = 5 // 2, n0 = 4, β0 = 6 // 1),
    (Jx = 1 // 2, Δ = 0 // 1, Jperp = 9 // 4, n0 = 4, β0 = 55 // 8),
    (Jx = 1 // 2, Δ = 1 // 2, Jperp = 3 // 1, n0 = 4, β0 = 29 // 8),
    (Jx = 1 // 2, Δ = 1 // 2, Jperp = 5 // 2, n0 = 4, β0 = 4 // 1),
    (Jx = 1 // 2, Δ = 1 // 2, Jperp = 2 // 1, n0 = 4, β0 = 19 // 4),
    (Jx = 1 // 2, Δ = 2 // 1, Jperp = 3 // 1, n0 = 4, β0 = 19 // 8),
    (Jx = 1 // 2, Δ = 2 // 1, Jperp = 5 // 2, n0 = 4, β0 = 11 // 4),
    (Jx = 1 // 2, Δ = 2 // 1, Jperp = 9 // 4, n0 = 4, β0 = 25 // 8),
    (Jx = 1 // 2, Δ = 3 // 1, Jperp = 4 // 1, n0 = 4, β0 = 7 // 4),
    (Jx = 1 // 2, Δ = 3 // 1, Jperp = 7 // 2, n0 = 4, β0 = 2 // 1),
    (Jx = 1 // 2, Δ = 3 // 1, Jperp = 3 // 1, n0 = 4, β0 = 5 // 2),
    # Composite-spin XXZ line J_× = 1 (J⊥ = 7/4 is right above the first-order transition for all Δ)
    (Jx = 1 // 1, Δ = 0 // 1, Jperp = 5 // 2, n0 = 4, β0 = 10 // 1),
    (Jx = 1 // 1, Δ = 0 // 1, Jperp = 2 // 1, n0 = 4, β0 = 12 // 1),
    (Jx = 1 // 1, Δ = 0 // 1, Jperp = 7 // 4, n0 = 4, β0 = 12 // 1),
    (Jx = 1 // 1, Δ = 1 // 2, Jperp = 5 // 2, n0 = 4, β0 = 9 // 1),
    (Jx = 1 // 1, Δ = 1 // 2, Jperp = 2 // 1, n0 = 4, β0 = 10 // 1),
    (Jx = 1 // 1, Δ = 1 // 2, Jperp = 7 // 4, n0 = 4, β0 = 12 // 1),
    (Jx = 1 // 1, Δ = 2 // 1, Jperp = 5 // 2, n0 = 4, β0 = 7 // 1),
    (Jx = 1 // 1, Δ = 2 // 1, Jperp = 2 // 1, n0 = 4, β0 = 9 // 1),
    (Jx = 1 // 1, Δ = 2 // 1, Jperp = 7 // 4, n0 = 4, β0 = 12 // 1),
    (Jx = 1 // 1, Δ = 3 // 1, Jperp = 5 // 2, n0 = 4, β0 = 7 // 1),
    (Jx = 1 // 1, Δ = 3 // 1, Jperp = 2 // 1, n0 = 4, β0 = 9 // 1),
    (Jx = 1 // 1, Δ = 3 // 1, Jperp = 7 // 4, n0 = 4, β0 = 12 // 1),
]
