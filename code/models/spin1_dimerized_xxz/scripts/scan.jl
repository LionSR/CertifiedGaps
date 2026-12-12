# Floating-point seed scan (diagnostic only) for the dimerized spin-1 XXZ chain at n0 = 2 cells.
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/models/spin1_dimerized_xxz/scripts/scan.jl

include(joinpath(dirname(@__DIR__), "src", "SpinOneDimerizedXXZ.jl"))
using .SpinOneDimerizedXXZ
using Printf, CertifiedGaps
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum
const M = SpinOneDimerizedXXZ

logZ(E, β) = (e0 = E[1]; -β * e0 + log(sum(exp(-β * (e - e0)) for e in E)))

for Δ in (0//1, 1//2, 3//2, 2//1, 5//2, 3//1)
    println("--- Delta = $(M.yaml_rat(Δ)) ---")
    for δ in (19//20, 9//10, 17//20, 4//5)
        m = M.model(Δ, δ)
        e2 = float_ring_spectrum(m, 2).E
        e4 = float_ring_spectrum(m, 4).E
        best = (0.0, 0//1, 1.0, 1.0)
        for num in 8:80
            β = num // 4
            bf = Float64(β)
            z2 = logZ(e2, bf)
            z4 = logZ(e4, bf)
            z42 = logZ(e4, 2 * bf)
            es = 1.0 - exp(z4 - 2 * z2)
            et = 1.0 - exp(z42 - 2 * z4)
            if es < 0.25 && et < 0.25
                r = try
                    certified_gap_bound(max(es, 0.0) + 1e-6, max(et, 0.0) + 1e-6, β)
                catch
                    nothing
                end
                if r !== nothing && r.bound !== nothing && r.bound > best[1]
                    best = (r.bound, β, es, et)
                end
            end
        end
        @printf("  delta=%5s  gap4=%.4f  beta0=%5s  es=%.5f  et=%.5f  bound=%.6f\n",
            M.yaml_rat(δ), e4[2] - e4[1], M.yaml_rat(best[2]), best[3], best[4], best[1])
    end
end
