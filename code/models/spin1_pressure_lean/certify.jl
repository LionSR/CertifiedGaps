# Generate results/certificate.json and code/leaderboard/Leaderboard/PressureSpinOneData.lean.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_pressure_lean/certify.jl
include(joinpath(@__DIR__, "src", "PressureLean.jl"))
PressureLean.certify()
