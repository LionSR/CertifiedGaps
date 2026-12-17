# Floating-point seed scan (diagnostic only) for the 3-state Potts chain in transverse and
# longitudinal fields at n0 = 4.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/potts3_longitudinal/scripts/scan.jl

include(joinpath(dirname(@__DIR__), "src", "Potts3Longitudinal.jl"))
using .Potts3Longitudinal
using Printf, CertifiedGaps
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum
const M = Potts3Longitudinal

logZ(E, β) = (e0 = E[1]; -β * e0 + log(sum(exp(-β * (e - e0)) for e in E)))

for g in (1//2, 3//4, 1//1, 3//2, 2//1)
    println("--- g = $(M.yaml_rat(g)) ---")
    for h in (1//1, 1//2, 1//4, 1//8)
        m = M.model(g, h)
        e4 = float_ring_spectrum(m, 4).E
        e8 = float_ring_spectrum(m, 8).E
        best = (0.0, 0//1, 1.0, 1.0)
        for num in 4:64
            β = num // 8
            bf = Float64(β)
            z4 = logZ(e4, bf)
            z8 = logZ(e8, bf)
            z82 = logZ(e8, 2 * bf)
            es = max(1.0 - exp(z8 - 2 * z4), 0.0) + 1e-10
            et = max(1.0 - exp(z82 - 2 * z8), 0.0) + 1e-10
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
        @printf("  h=%4s  gap8=%.4f  beta0=%5s  es=%.2e  et=%.2e  bound=%.6f\n",
            M.yaml_rat(h), e8[2] - e8[1], M.yaml_rat(best[2]), best[3], best[4], best[1])
    end
end
