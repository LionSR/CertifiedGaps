using CertifiedGaps.Results: write_result
include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 2 || error("usage: search_time.jl LENGTH OUTPUT")
write_result(ARGS[2], Pilot.ThermalSearch.proposal(parse(Int, ARGS[1])))
