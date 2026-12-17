#!/usr/bin/env julia
# Verify all 18 two-leg Ising ladder (g, h) certificates (pass --full for fresh L = 8 Ritz replay).

include(joinpath(@__DIR__, "src", "TwoLegTFIMLongitudinal.jl"))
using .TwoLegTFIMLongitudinal

const FULL = "--full" in ARGS
TwoLegTFIMLongitudinal.check(; full = FULL)
