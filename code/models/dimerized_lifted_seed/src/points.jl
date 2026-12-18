# The certified points. κ, β₀, β′, q, r, j, l come from scripts/scan_seed.jl; nothing depends on
# how they were found.
const POINTS = Dict(
    "delta_1_10" => Point(1 // 10, Q(9144905, 10^7), Q(22), Q.([4]), 10, 1, 8, 9),
    "delta_1_20" => Point(1 // 20, Q(8967517, 10^7), Q(28), Q.([4]), 10, 2, 8, 15),
)
