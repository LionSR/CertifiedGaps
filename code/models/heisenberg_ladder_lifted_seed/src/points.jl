# The certified points. κ, β₀, β′, q, r, j, l come from scripts/scan_seed.jl; nothing depends on
# how they were found.
const POINTS = Dict(
    "Jperp_1" => Point(1 // 1, Q(11560862, 10^7), Q(16), Q.([4, 5]), 12, 2, 8, 15),
    "Jperp_1_L24" => Point(1 // 1, Q(11560862, 10^7), Q(16), Q.([4, 5]), 12, 1, 1, 1),
    "Jperp_2" => Point(2 // 1, Q(17186916, 10^7), Q(9), Q.([3]), 10, 1, 4, 5),
)

# Points that use the stored levels and the trial tensor of another point: the seed at 24 rungs
# is read off the trace table of `Jperp_1` without the temperature lift.
const SHARED_DATA = Dict("Jperp_1_L24" => "Jperp_1")
