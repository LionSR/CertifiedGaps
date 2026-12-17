#!/usr/bin/env julia
# Verify all 16 two-leg spin-1/2 XXZ ladder certificates (pass --full for full spectral replay).

include(joinpath(@__DIR__, "src", "XXZLadder.jl"))
using .XXZLadder

const FULL = "--full" in ARGS
XXZLadder.check(; full = FULL)
