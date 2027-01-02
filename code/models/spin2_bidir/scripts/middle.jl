include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 1 || error("usage: middle.jl OUTPUT")
trials = Pilot.Middle.proposal()
println("Intermediate bounds ", Pilot.Middle.record(ARGS[1], trials))
