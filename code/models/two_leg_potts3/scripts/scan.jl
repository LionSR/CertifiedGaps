# Floating-point seed scan (diagnostic only) for the two-leg 3-state quantum Potts ladder
# at n₀ = 2 rungs (complete) and n₀ = 3 rungs (coupled Ritz).
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/two_leg_potts3/scripts/scan.jl
include(joinpath(dirname(@__DIR__), "src", "TwoLegPotts3.jl"))
using Printf, IntervalArithmetic
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum
using CertifiedGaps.RitzBounds: log_partition_lower
BLAS.set_num_threads(1)

logZ(E, β) = (e0 = E[1]; -β * e0 + log(sum(exp(-β * (e - e0)) for e in E)))

for g in (8//1, 7//1, 6//1, 5//1, 9//2, 17//4, 4//1)
    m = potts_ladder_model(g)
    e3 = float_ring_spectrum(m, 3).E
    p6 = doubled_ring_bounds(g)
    e6_all = Float64[]
    for blk in p6
        for ev in blk.upper, _ in 1:blk.multiplicity
            push!(e6_all, ev)
        end
    end
    sort!(e6_all)
    gap6 = e6_all[2] - e6_all[1]
    best = (0.0, 0//1, 1.0, 1.0)
    for num in 2:32
        β = num // 16
        bf = Float64(β)
        z3 = logZ(e3, bf)
        z3_2 = logZ(e3, 2 * bf)
        z6_lo = inf(log_partition_lower(p6, β))
        z6_2_lo = inf(log_partition_lower(p6, 2 * β))
        es = max(1.0 - exp(z6_lo - 2 * z3), 0.0) + 1e-8
        et = max(1.0 - exp(z6_2_lo - 2 * z3_2) * exp(z3_2 - 2 * z3)^2, 0.0) + 1e-8
        if es < 0.25 && et < 0.25
            r = try
                certified_gap_bound(es, et, β)
            catch
                nothing
            end
            if r !== nothing && r.bound !== nothing && r.bound > best[1]
                best = (r.bound, β, es, et)
            end
        end
    end
    @printf("g=%5s  gap6=%.4f  beta0=%5s  es=%.4f  et=%.4f  bound=%.6f\n",
        string(g), gap6, string(best[2]), best[3], best[4], best[1])
end
