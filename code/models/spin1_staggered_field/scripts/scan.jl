# Floating-point and Ritz screening scan (diagnostic only) for the spin-1 Heisenberg chain in a
# staggered field, comparing n₀ = 4 complete spectra and coupled n₀ = 6 Ritz seeds.
#     julia --project=code/julia code/models/spin1_staggered_field/scripts/scan.jl
include(joinpath(dirname(@__DIR__), "src", "SpinOneStaggeredField.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

const BLOCKING = (; cell = 2,
    charge = [a - b for a in (1, 0, -1) for b in (1, 0, -1)], modulus = 0)

function _spec_logZ(spec, b)
    e0 = spec.E[1]
    return -b * e0 + log(sum(exp(-b * (e - e0)) for e in spec.E))
end

println("Field h | Δ_12 (Ritz) | best n0=4 (complete) | best n0=6 (coupled Ritz)")
for h in [4 // 1, 3 // 1, 2 // 1, 3 // 2, 1 // 1, 3 // 4, 7 // 10, 5 // 8, 1 // 2]
    m = site_model(h)
    cm = cell_model(m, 2; charge = BLOCKING.charge, modulus = 0)
    s4, s8 = float_ring_spectrum(cm, 2), float_ring_spectrum(cm, 4)
    b4, β4 = 0.0, 0 // 1
    for β in 1 // 2:1 // 8:5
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
            if res !== nothing && res.bound !== nothing && Float64(res.bound) > b4
                b4, β4 = Float64(res.bound), β
            end
        end
    end
    s6 = verified_ring_spectrum(m, 6)
    p12 = doubled_ring_bounds(h)
    all_u = sort(vcat([fill(u, b.multiplicity) for b in p12 for u in b.upper]...))
    gap12 = all_u[2] - all_u[1]
    b6, β6 = 0.0, 0 // 1
    for β in 1 // 1:1 // 8:5
        sd = coupled_seed_bounds(m, 6, β; small = s6, large = p12)
        res = try; certified_gap_bound(sd.eps_s, sd.eps_t, β); catch; nothing; end
        if res !== nothing && res.bound !== nothing && Float64(res.bound) > b6
            b6, β6 = Float64(res.bound), β
        end
    end
    println("h=$h | Δ_12=$(round(gap12; digits = 4)) | " *
            "β=$β4 b=$(round(b4; digits = 5)) | β=$β6 b=$(round(b6; digits = 5))")
    flush(stdout)
end
