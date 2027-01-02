include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 3 || error("usage: twists.jl BULK_TRIAL LONG_MOMENTS OUTPUT")
Pilot.Bulk.check(ARGS[1])
trial = Pilot.read_result(ARGS[1])["trial"]
rows = Pilot.Long.check(ARGS[2], trial)
links = Pilot.TwistSearch.proposal()
probe = Pilot.Twists.probe()
result = Pilot.Twists.record(ARGS[3], links, probe, rows)
println("Under the incoming trace assumption, the results are ", result)
