# β₀ scan of the coupled seeds at n₀ = 6 rungs (screening of rigorous inputs):
# for each J of RITZ_SEEDS, evaluates the coupled defects from the complete verified 6-rung
# spectrum and the stored 12-rung Ritz bounds (results/ritz_bounds_12_rungs_J*.json.gz) on
# β₀ = k/8, plus a check with the bounds truncated to 8 levels per block.
#
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/heisenberg_ladder/scripts/ritz_scan.jl [p q lo hi]
using CertifiedGaps, CertifiedGaps.VerifiedSpectra, CertifiedGaps.RitzBounds, CertifiedGaps.Seeds
using Printf
include(joinpath(@__DIR__, "..", "src", "HeisenbergLadder.jl"))
using .HeisenbergLadder: ladder_model, RITZ_N0, RITZ_SEEDS, partial_spectrum_path

function scan(J, lo, hi)
    large = read_partial_spectrum(partial_spectrum_path(J))
    short = [PartialBlock(b.upper[1:min(8, end)], b.multiplicity, b.label) for b in large]
    small = verified_ring_spectrum(ladder_model(J), RITZ_N0)
    best_b, best_beta = 0.0, 0 // 1
    for k in lo:hi
        β = big(k) // 8
        zn = log_partition_enclosure(small, β)
        c = coupled_seed_defects(zn, log_partition_lower(large, β), log_partition_lower(large, 2β))
        c8 = coupled_seed_defects(zn, log_partition_lower(short, β),
            log_partition_lower(short, 2β))
        b = (c.eps_s < 1 && c.eps_t < 1) ? certified_gap_bound(c.eps_s, c.eps_t, β).bound : nothing
        b8 = (c8.eps_s < 1 && c8.eps_t < 1) ?
            certified_gap_bound(c8.eps_s, c8.eps_t, β).bound : nothing
        @printf("J=%s beta0=%s eps_s=%.7f eps_t=%.7f bound=%s (8 levels: %s)\n", J, β,
            Float64(c.eps_s), Float64(c.eps_t), something(b, "-"), something(b8, "-"))
        if b !== nothing && b > best_b
            best_b, best_beta = b, β
        end
    end
    println("best J=$J: beta0=$best_beta bound=$best_b")
end

if isempty(ARGS)
    for (J, β0) in sort!(collect(RITZ_SEEDS); rev = true)
        k = Int(8β0)
        scan(J, max(8, k - 6), k + 6)
    end
else
    scan(parse(BigInt, ARGS[1]) // parse(BigInt, ARGS[2]), parse(Int, ARGS[3]),
        parse(Int, ARGS[4]))
end
