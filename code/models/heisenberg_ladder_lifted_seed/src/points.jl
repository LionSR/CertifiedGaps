# The certified points. κ, β₀, β′, q, r, j, l come from scripts/scan_seed.jl; nothing depends on
# how they were found.
const POINTS = Dict(
    "Jperp_1" => Point(1 // 1, Q(11560862, 10^7), Q(16), Q.([4, 5]), 12, 2, 8, 15),
    "Jperp_2" => Point(2 // 1, Q(17186916, 10^7), Q(9), Q.([3]), 10, 1, 4, 5),
)
