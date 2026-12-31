# The certified points. The shift, the inverse temperatures and the grid were chosen with
# scripts/scan.jl; nothing depends on how they were found.
const POINTS = Dict(
    "Jperp_1" => Setup("Jperp_1", Q(115608621, 10^8), Q(29, 2), Q.([11, 12]), 24, 16384,
        8200, 1685, 1800, Q(71, 200), (Q(25, big(10)^262), Q(5, big(10)^261))),
    "Jperp_2" => Setup("Jperp_2", Q(17186916, 10^7), Q(9), Q.([6, 7, 9]), 20, 16384,
        8200, 600, 640, Q(203, 200), (Q(35, big(10)^267), Q(7, big(10)^266))),
)
