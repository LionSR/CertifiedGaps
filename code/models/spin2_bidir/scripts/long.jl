include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 2 || error("usage: long.jl BULK_TRIAL OUTPUT")
Pilot.Bulk.check(ARGS[1])
trial = Pilot.read_result(ARGS[1])["trial"]
Pilot.Long.record(ARGS[2], trial)
