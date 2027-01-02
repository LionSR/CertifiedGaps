include(joinpath(@__DIR__, "src", "Pilot.jl"))
include(joinpath(@__DIR__, "src", "ProjectedGap.jl"))

isempty(ARGS) || ARGS == ["--full"] || error("usage: check.jl [--full]")
ProjectedGap.check(joinpath(@__DIR__, "results"); full = !isempty(ARGS))
