# Produce the Heisenberg ladder gap certificates in results/ with the shared core:
#
#   julia --project=code/julia code/models/heisenberg_ladder/certify.jl suite
#       n₀ = 4 complete-spectrum suite: certificate_J<tag>.json and results/suite.json
#   julia --project=code/julia code/models/heisenberg_ladder/certify.jl ritz [p q] [--fresh]
#       n₀ = 6 coupled seeds (RITZ_SEEDS): verified 6-rung spectrum + 12-rung Ritz bounds
#       (reusing stored ritz_bounds_12_rungs_J<tag>.json.gz unless --fresh is passed)
#       -> certificate_J<tag>_n0_6_beta_<btag>.json and results/ritz_summary.json
#   julia --project=code/julia code/models/heisenberg_ladder/certify.jl
#       both suite and ritz
include(joinpath(@__DIR__, "src", "HeisenbergLadder.jl"))

args = filter(!=("--fresh"), ARGS)
reuse_partial = !("--fresh" in ARGS)
step = isempty(args) ? "all" : args[1]
step in ("all", "suite", "ritz") || error("usage: certify.jl [suite | ritz [p q]] [--fresh]")
step in ("all", "suite") && HeisenbergLadder.produce()
if step == "ritz"
    if length(args) == 1
        HeisenbergLadder.produce_ritz(; reuse_partial)
    elseif length(args) == 3
        J = parse(BigInt, args[2]) // parse(BigInt, args[3])
        HeisenbergLadder.produce_ritz([J]; reuse_partial)
    else
        error("usage: certify.jl ritz [p q] [--fresh]")
    end
elseif step == "all"
    HeisenbergLadder.produce_ritz(; reuse_partial)
end
