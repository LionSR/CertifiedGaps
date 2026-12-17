# Floating-point seed and gap scan (diagnostic only) for the dimerized spin-1/2 XXZ chain across
# Delta ∈ {1/2, 2, 3} and delta ∈ [1/4, 4/5] at n₀ = 4 cells (L = 4, 8 cells = 8, 16 spins).
#     julia --project=code/julia code/models/dimerized_xxz/scripts/scan.jl
include(joinpath(dirname(@__DIR__), "src", "DimerizedXXZ.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

function _spec_logZ(spec, b)
    e0 = spec.E[1]
    return -b * e0 + log(sum(exp(-b * (e - e0)) for e in spec.E))
end

for Δ in [1 // 2, 2 // 1, 3 // 1]
    println("--- Delta = $Δ ---")
    for δ in [4 // 5, 7 // 10, 3 // 5, 1 // 2, 2 // 5, 3 // 10, 1 // 4]
        m = rotated_model(Δ, δ)
        s4, s8 = float_ring_spectrum(m, 4), float_ring_spectrum(m, 8)
        gap8 = s8.E[2] - s8.E[1]
        best = (β = 0 // 1, b = 0.0, es = 1.0, et = 1.0)
        for β in 2 // 1:1 // 4:12
            bf = Float64(β)
            l1, l2, l3 = _spec_logZ(s4, bf), _spec_logZ(s8, bf), _spec_logZ(s8, 2bf)
            es, et = 1.0 - exp(l2 - 2l1), 1.0 - exp(l3 - 2l2)
            if 0 < es < 0.25 && 0 < et < 0.25
                res = try
                    certified_gap_bound(RationalBig(round(es * 1e9)) // 10^9 + 1 // 10^7,
                                        RationalBig(round(et * 1e9)) // 10^9 + 1 // 10^7, β)
                catch
                    nothing
                end
                if res !== nothing && res.bound !== nothing && Float64(res.bound) > best.b
                    best = (β = β, b = Float64(res.bound), es = es, et = et)
                end
            end
        end
        println("Δ=$Δ δ=$δ | Δ_8=$(round(gap8; digits = 4)) | " *
                "n0=4 β=$(best.β) b=$(round(best.b; digits = 5)) " *
                "(es=$(round(best.es; digits = 4)), et=$(round(best.et; digits = 4)))")
        flush(stdout)
    end
end
