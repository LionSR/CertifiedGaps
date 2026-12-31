using CertifiedGaps.Results: read_result
include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 2 || error("usage: measure.jl PROPOSAL RESULT")
trial = read_result(ARGS[1])
step = Pilot.record(trial, ARGS[2])
println("Conditional upper bound ", step.coupled, " against ", step.target)
