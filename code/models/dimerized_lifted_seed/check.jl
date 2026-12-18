# Verify the stored certificates; throws on any mismatch.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/dimerized_lifted_seed/check.jl
#     ... check.jl --full       # also recomputes the levels of the rings of 8, 10, 12 cells
#     ... check.jl delta_1_10     # only the named points
#
# The fast check verifies the hashes, the exact reflection-positivity identities, the trial
# energy, the complete spectra of the rings of 4 and 6 cells, the tail bounds and traces from
# the stored levels, and every exact condition of the seed.
include(joinpath(@__DIR__, "src", "DimerizedLiftedSeed.jl"))
let ids = filter(!startswith("--"), ARGS)
    for id in (isempty(ids) ? sort!(collect(keys(DimerizedLiftedSeed.POINTS))) : ids)
        DimerizedLiftedSeed.check(id; full = "--full" in ARGS)
    end
end
