#!/usr/bin/env julia
# Generate all 16 complete verified n0 = 4 rung certificates for the two-leg spin-1/2 XXZ ladder.

include(joinpath(@__DIR__, "src", "XXZLadder.jl"))
using .XXZLadder

XXZLadder.produce()
