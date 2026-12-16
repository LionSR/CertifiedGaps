# Verify results/suite.json, results/ritz_summary.json, and every core certificate; throws on
# any mismatch.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder/check.jl            # fast: no 8-rung or 12-rung replay
#     ... check.jl --full                                   # recomputes all spectra & Ritz bounds
#
# The fast check re-derives the hashes, the exact frame and RP identities, every grid decision
# from its stored rational defects, each n₀ = 4 core certificate against its point and the Lean
# seed with the exact rational chain (`check_point(...; spectra = false)`), the continuations,
# the coverage and witnesses of the all-β exclusions and the README claims; and for every n₀ = 6
# coupled seed in results/ritz_summary.json, re-derives the coupled defects from a freshly
# verified 6-rung spectrum and the stored hash-pinned 12-rung Ritz bounds, plus the 4-rung gap
# covering L = 4. `--full` also recomputes every verified spectrum of the n₀ = 4 suite and all
# 12-rung Rayleigh–Ritz bounds from scratch.
include(joinpath(@__DIR__, "src", "HeisenbergLadder.jl"))
full = "--full" in ARGS
HeisenbergLadder.check(; full)
HeisenbergLadder.check_ritz(; full)
