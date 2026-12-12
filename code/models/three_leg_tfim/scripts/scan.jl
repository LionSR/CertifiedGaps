# Screening scan (diagnostic only) for the three-leg TFIM ladder comparing even n₀ = 2 complete
# spectra (L = 2, 4) and odd n₀ = 3 coupled Ritz seeds (L = 3, 6).
#     julia --project=code/julia code/models/three_leg_tfim/scripts/scan.jl
include(joinpath(dirname(@__DIR__), "src", "ThreeLegTFIM.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

function _spec_logZ(spec, b)
    e0 = spec.E[1]
    return -b * e0 + log(sum(exp(-b * (e - e0)) for e in spec.E))
end

for g in [10 // 1, 8 // 1, 7 // 1, 6 // 1, 11 // 2, 21 // 4, 5 // 1]
    m = ladder_model(g)
    s2, s4 = float_ring_spectrum(m, 2), float_ring_spectrum(m, 4)
    b2, β2 = 0.0, 0 // 1
    for β in 1 // 4:1 // 16:2
        bf = Float64(β)
        l1, l2, l3 = _spec_logZ(s2, bf), _spec_logZ(s4, bf), _spec_logZ(s4, 2bf)
        es, et = 1.0 - exp(l2 - 2l1), 1.0 - exp(l3 - 2l2)
        if 0 < es < 0.25 && 0 < et < 0.25
            res = try
                certified_gap_bound(RationalBig(round(es * 1e9)) // 10^9 + 1 // 10^7,
                                    RationalBig(round(et * 1e9)) // 10^9 + 1 // 10^7, β)
            catch
                nothing
            end
            if res !== nothing && res.bound !== nothing && Float64(res.bound) > b2
                b2, β2 = Float64(res.bound), β
            end
        end
    end
    s3 = verified_ring_spectrum(m, 3)
    p6 = doubled_ring_bounds(g)
    all_u = sort(vcat([fill(u, b.multiplicity) for b in p6 for u in b.upper]...))
    gap6 = all_u[2] - all_u[1]
    b3, β3 = 0.0, 0 // 1
    for β in 1 // 4:1 // 32:2
        sd = coupled_seed_bounds(m, 3, β; small = s3, large = p6,
            positive_transfer = POSITIVE_TRANSFER)
        res = try; certified_gap_bound(sd.eps_s, sd.eps_t, β); catch; nothing; end
        if res !== nothing && res.bound !== nothing && Float64(res.bound) > b3
            b3, β3 = Float64(res.bound), β
        end
    end
    println("g=$g | Δ_6≈$(round(gap6; digits = 4)) | n0=2 β=$β2 b=$(round(b2; digits = 5)) | " *
            "n0=3 β=$β3 b=$(round(b3; digits = 5))")
    flush(stdout)
end
