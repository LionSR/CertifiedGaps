include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

length(ARGS) == 1 || error("usage: seed.jl OUTPUT")
result = Pilot.save_seed(only(ARGS))
println("Using moments of orders two through eight, F(16,3) <= ",
        ceil(BigInt, 10^8*result.tighter), " in units of 10^-8")
