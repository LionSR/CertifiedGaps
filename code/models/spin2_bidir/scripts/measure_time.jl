using CertifiedGaps.Results: read_result
include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 2 || error("usage: measure_time.jl TRIAL OUTPUT")
proposal = read_result(ARGS[1])
t = proposal isa AbstractDict ? proposal["trial"] : proposal
step = Pilot.save_time(ARGS[2], t)
println("Thermal upper bound ", step.coupled, " against ", step.target)
