# Certified parameter points for the two-leg spin-1/2 XYZ ladder at fixed (J_x, J_y) = (1, 1/2).
# Kept outside `SOURCES` so adding new points does not invalidate existing certificate hashes.
const PointSpec = NamedTuple{
    (:Jz, :Jperp, :n0, :β0),
    Tuple{Rational{Int}, Rational{Int}, Int, Rational{Int}},
}
const POINTS = PointSpec[]
