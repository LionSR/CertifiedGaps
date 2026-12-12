#!/usr/bin/env julia
# Generate all 18 coupled n0 = 4 Ritz certificates for the two-leg Ising ladder in (g, h) fields.

include(joinpath(@__DIR__, "src", "TwoLegTFIMLongitudinal.jl"))
using .TwoLegTFIMLongitudinal

TwoLegTFIMLongitudinal.produce()
