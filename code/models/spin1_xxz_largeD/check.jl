#!/usr/bin/env julia
# Verify all 16 spin-1 XXZ-D chain certificates (pass --full for fresh L = 12 Ritz replay).

include(joinpath(@__DIR__, "src", "SpinOneXXZLargeD.jl"))
using .SpinOneXXZLargeD

const FULL = "--full" in ARGS
SpinOneXXZLargeD.check(; full = FULL)
