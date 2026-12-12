#!/usr/bin/env julia
# Generate all 12 coupled n0 = 4 Ritz certificates for the staggered-field Heisenberg ladder.

include(joinpath(@__DIR__, "src", "HeisenbergLadderStaggeredField.jl"))
using .HeisenbergLadderStaggeredField

HeisenbergLadderStaggeredField.produce()
