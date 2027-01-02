# Additional twisted spectra at 11 and 13 sites for the odd-ring comparison.
include(joinpath(@__DIR__, "..", "src", "SpinOneExcitations.jl"))
SpinOneExcitations.OddMoments.generate()
