# Verify the stored certificates; throws on any mismatch.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/check.jl
#     ... check.jl --full       # also recomputes the levels of the rings of 8, 10, 12 rungs
#     ... check.jl Jperp_1      # only the named points
#
# The fast check verifies the hashes, the exact reflection-positivity identities, the trial
# state on the end ring, the complete spectra of the rings of 4 and 6 rungs, the trace bounds
# from the stored levels, every step of the pressure comparison in interval arithmetic, the
# rings below the grid, and the doubling chain from the seed.
include(joinpath(@__DIR__, "src", "LadderPressure.jl"))
let ids = filter(!startswith("--"), ARGS)
    for id in (isempty(ids) ? sort!(collect(keys(LadderPressure.POINTS))) : ids)
        LadderPressure.check(id; full = "--full" in ARGS)
    end
end
