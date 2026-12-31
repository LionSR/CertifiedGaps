# The certified points. The shift, the inverse temperatures, the grid and the range of the
# momentum trials were chosen with scripts/scan.jl; nothing depends on how they were found.
const POINTS = Dict(
    "Jperp_1" => Setup("Jperp_1", Q(115608621, 10^8), Q(12), Q.([11, 12]), 24, 16384,
        8200, 1500, 1600, Q(21, 50), (Q(14, big(10)^276), Q(28, big(10)^276)), (40, 420), 10),
    "Jperp_2" => Setup("Jperp_2", Q(17186916, 10^7), Q(9), Q.([6, 7, 9]), 20, 16384,
        8200, 600, 640, Q(203, 200), (Q(35, big(10)^267), Q(7, big(10)^266)), (0, -1), 20),
)
