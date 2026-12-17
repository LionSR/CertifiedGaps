# Coupled n₀ = 10 seeds (g, h, n0, β0, L0) certified by certify.jl and checked by check.jl.
# This file is outside `SOURCES`, so adding a point leaves existing certificates' hashes valid.
# Points with L0 = 6 bridge L ∈ {6, 8} by verified spectral gaps; (1/4, 1/40) and (1/2, 1/40)
# use L0 = 10 because the finite-volume false-vacuum gap 2Lh at L = 6, 8 lies below the L ≥ 10
# certified bound.
const RITZ_POINTS = [
    (; g = 1 // 4, h = 1 // 40, n0 = RITZ_N0, β0 = 31 // 1, L0 = 10),
    (; g = 1 // 2, h = 1 // 40, n0 = RITZ_N0, β0 = 107 // 4, L0 = 10),
    (; g = 3 // 4, h = 1 // 40, n0 = RITZ_N0, β0 = 15 // 1, L0 = 6),
    (; g = 3 // 4, h = 1 // 4, n0 = RITZ_N0, β0 = 21 // 4, L0 = 6),
    (; g = 1 // 1, h = 3 // 100, n0 = RITZ_N0, β0 = 10 // 1, L0 = 6),
    (; g = 1 // 1, h = 1 // 20, n0 = RITZ_N0, β0 = 7 // 1, L0 = 6),
    (; g = 1 // 1, h = 1 // 10, n0 = RITZ_N0, β0 = 5 // 1, L0 = 6),
    (; g = 1 // 1, h = 1 // 4, n0 = RITZ_N0, β0 = 9 // 2, L0 = 6),
    (; g = 1 // 1, h = 1 // 2, n0 = RITZ_N0, β0 = 9 // 2, L0 = 6),
    (; g = 3 // 2, h = 1 // 40, n0 = RITZ_N0, β0 = 9 // 2, L0 = 6),
    (; g = 3 // 2, h = 1 // 20, n0 = RITZ_N0, β0 = 9 // 2, L0 = 6),
    (; g = 3 // 2, h = 1 // 10, n0 = RITZ_N0, β0 = 4 // 1, L0 = 6),
    (; g = 3 // 2, h = 1 // 4, n0 = RITZ_N0, β0 = 15 // 4, L0 = 6),
    (; g = 3 // 2, h = 1 // 2, n0 = RITZ_N0, β0 = 15 // 4, L0 = 6),
    (; g = 2 // 1, h = 1 // 40, n0 = RITZ_N0, β0 = 13 // 4, L0 = 6),
    (; g = 2 // 1, h = 1 // 20, n0 = RITZ_N0, β0 = 13 // 4, L0 = 6),
    (; g = 2 // 1, h = 1 // 10, n0 = RITZ_N0, β0 = 13 // 4, L0 = 6),
    (; g = 2 // 1, h = 1 // 4, n0 = RITZ_N0, β0 = 13 // 4, L0 = 6),
]
