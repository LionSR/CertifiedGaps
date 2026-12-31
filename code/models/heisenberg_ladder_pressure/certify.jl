# Generate the certificates of src/points.jl (or of the ids given as arguments) from the stored
# levels and trial tensors of code/models/heisenberg_ladder_lifted_seed.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/certify.jl
include(joinpath(@__DIR__, "src", "LadderPressure.jl"))
let ids = isempty(ARGS) ? sort!(collect(keys(LadderPressure.POINTS))) : ARGS
    foreach(LadderPressure.certify, ids)
end
