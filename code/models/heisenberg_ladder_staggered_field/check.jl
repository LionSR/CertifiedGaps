#!/usr/bin/env julia
# Verify all 12 staggered-field Heisenberg ladder certificates (pass --full for fresh L = 8 Ritz).

include(joinpath(@__DIR__, "src", "HeisenbergLadderStaggeredField.jl"))
using .HeisenbergLadderStaggeredField

const FULL = "--full" in ARGS
HeisenbergLadderStaggeredField.check(; full = FULL)
