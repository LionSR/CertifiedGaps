"""
Certified parameter points for the spin-1/2 XYZ chain in a staggered field at fixed
`(Jx, Jy) = (1, 1/2)` across `Jz ∈ {0, 1/2, 2, 3}` and `n0 = 6` sites (covering every even
`L ≥ 6` sites). Kept separate from `SOURCES` so adding a point does not invalidate stored
certificates.
"""
const POINTS = [
    # Transverse-dominant Jz = 0 (anisotropic XY in staggered z-field)
    (Jx = 1//1, Jy = 1//2, Jz = 0//1, h = 1//1,  n0 = 6, β0 = 29//4, gap12 = "0.7500"),
    (Jx = 1//1, Jy = 1//2, Jz = 0//1, h = 3//4,  n0 = 6, β0 = 17//2, gap12 = "0.5002"),
    # Transverse-dominant Jz = 1/2 (x-dominant XYZ in staggered z-field)
    (Jx = 1//1, Jy = 1//2, Jz = 1//2, h = 1//1,  n0 = 6, β0 = 11//2, gap12 = "1.2081"),
    (Jx = 1//1, Jy = 1//2, Jz = 1//2, h = 3//4,  n0 = 6, β0 = 6//1,  gap12 = "0.9384"),
    (Jx = 1//1, Jy = 1//2, Jz = 1//2, h = 1//2,  n0 = 6, β0 = 27//4, gap12 = "0.6529"),
    (Jx = 1//1, Jy = 1//2, Jz = 1//2, h = 3//8,  n0 = 6, β0 = 13//2, gap12 = "0.4994"),
    # Ising-like z-Neel Jz = 2
    (Jx = 1//1, Jy = 1//2, Jz = 2//1, h = 1//2,  n0 = 6, β0 = 15//4, gap12 = "2.0138"),
    (Jx = 1//1, Jy = 1//2, Jz = 2//1, h = 1//4,  n0 = 6, β0 = 4//1,  gap12 = "1.6040"),
    (Jx = 1//1, Jy = 1//2, Jz = 2//1, h = 1//8,  n0 = 6, β0 = 6//1,  gap12 = "1.2635"),
    # Strong z-Neel Jz = 3
    (Jx = 1//1, Jy = 1//2, Jz = 3//1, h = 1//2,  n0 = 6, β0 = 3//1,  gap12 = "2.9740"),
    (Jx = 1//1, Jy = 1//2, Jz = 3//1, h = 1//4,  n0 = 6, β0 = 7//2,  gap12 = "2.5503"),
    (Jx = 1//1, Jy = 1//2, Jz = 3//1, h = 1//8,  n0 = 6, β0 = 11//2, gap12 = "1.4023"),
]
