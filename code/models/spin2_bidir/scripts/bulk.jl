include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 1 || error("usage: bulk.jl OUTPUT")
trial = Pilot.BulkSearch.proposal()
Pilot.Bulk.record(only(ARGS), trial)
println("Bulk lower bound ", Pilot.Bulk.check(only(ARGS)))
