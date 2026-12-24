# Generate the certificates of src/points.jl (or of the ids given as arguments) from the stored
# trial tensors; levels that are not stored yet are computed first.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/dimerized_lifted_seed/certify.jl
include(joinpath(@__DIR__, "src", "DimerizedLiftedSeed.jl"))
let ids = isempty(ARGS) ? sort!(collect(keys(DimerizedLiftedSeed.POINTS))) : ARGS
    foreach(DimerizedLiftedSeed.certify, ids)
end
