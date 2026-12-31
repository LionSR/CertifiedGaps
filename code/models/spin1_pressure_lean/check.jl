# Verify the stored certificate; throws on any mismatch.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_pressure_lean/check.jl
#     ... check.jl --full     # also recomputes the inputs taken from spin1_all_lengths
#
# The fast check verifies the hashes, every integer condition that the Lean kernel checks, the
# Lean data file and the chain. The full check also recomputes the bounds at t₀ = 29/2, the
# trial energies and the ground-energy test of spin1_all_lengths and compares them with the
# numerical hypotheses of the Lean theorem.
include(joinpath(@__DIR__, "src", "PressureLean.jl"))
PressureLean.check(; full = "--full" in ARGS)
