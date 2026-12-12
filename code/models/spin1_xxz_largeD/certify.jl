#!/usr/bin/env julia
# Generate all 16 coupled n0 = 6 Ritz certificates for the spin-1 XXZ-D chain.

include(joinpath(@__DIR__, "src", "SpinOneXXZLargeD.jl"))
using .SpinOneXXZLargeD

SpinOneXXZLargeD.produce()
