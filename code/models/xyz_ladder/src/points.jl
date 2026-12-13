# Certified parameter points for the two-leg spin-1/2 XYZ ladder at fixed (J_x, J_y) = (1, 1/2).
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:Jz, :Jperp, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}
const POINTS = PointSpec[
    # Planar asymmetric XY legs (J_x = 1, J_y = 1/2, J_z = 0)
    (Jz = 0 // 1, Jperp = 4 // 1, n0 = 4, β0 = 9 // 4),
    (Jz = 0 // 1, Jperp = 7 // 2, n0 = 4, β0 = 19 // 8),
    (Jz = 0 // 1, Jperp = 3 // 1, n0 = 4, β0 = 11 // 4),
    (Jz = 0 // 1, Jperp = 5 // 2, n0 = 4, β0 = 25 // 8),
    (Jz = 0 // 1, Jperp = 2 // 1, n0 = 4, β0 = 4 // 1),
    (Jz = 0 // 1, Jperp = 15 // 8, n0 = 4, β0 = 35 // 8),
    # Easy-plane XYZ legs (J_x = 1, J_y = 1/2, J_z = 1/4)
    (Jz = 1 // 4, Jperp = 4 // 1, n0 = 4, β0 = 9 // 4),
    (Jz = 1 // 4, Jperp = 7 // 2, n0 = 4, β0 = 19 // 8),
    (Jz = 1 // 4, Jperp = 3 // 1, n0 = 4, β0 = 11 // 4),
    (Jz = 1 // 4, Jperp = 5 // 2, n0 = 4, β0 = 25 // 8),
    (Jz = 1 // 4, Jperp = 2 // 1, n0 = 4, β0 = 31 // 8),
    (Jz = 1 // 4, Jperp = 15 // 8, n0 = 4, β0 = 35 // 8),
    # Easy-axis XYZ legs (J_x = 1, J_y = 1/2, J_z = 3/2)
    (Jz = 3 // 2, Jperp = 4 // 1, n0 = 4, β0 = 2 // 1),
    (Jz = 3 // 2, Jperp = 7 // 2, n0 = 4, β0 = 9 // 4),
    (Jz = 3 // 2, Jperp = 3 // 1, n0 = 4, β0 = 21 // 8),
]
