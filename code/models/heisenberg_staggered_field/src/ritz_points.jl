# Coupled n₀ = 12 seeds (h, n0, β0) certified by certify.jl and checked by check.jl.
# This file is outside `SOURCES`, so adding a point leaves existing certificates' hashes valid.
const RITZ_POINTS = [
    (; h = 1 // 1, n0 = RITZ_N0, β0 = 7 // 1),
    (; h = 3 // 4, n0 = RITZ_N0, β0 = 57 // 8),
    (; h = 1 // 2, n0 = RITZ_N0, β0 = 29 // 4),
    (; h = 7 // 20, n0 = RITZ_N0, β0 = 15 // 2),
    (; h = 1 // 4, n0 = RITZ_N0, β0 = 63 // 8),
    (; h = 3 // 20, n0 = RITZ_N0, β0 = 9 // 1),
]
