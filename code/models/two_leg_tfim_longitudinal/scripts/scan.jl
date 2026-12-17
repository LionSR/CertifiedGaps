#!/usr/bin/env julia
# Diagnostic scan over the canonical two-leg Ising ladder (g, h) points (floating-point Ritz).

include(joinpath(@__DIR__, "..", "src", "TwoLegTFIMLongitudinal.jl"))
using .TwoLegTFIMLongitudinal
using CertifiedGaps, CertifiedGaps.VerifiedSpectra, CertifiedGaps.RitzBounds
using CertifiedGaps.GapCertificates: coupled_seed_bounds

for (g, h, β0) in TwoLegTFIMLongitudinal.POINTS
    m = TwoLegTFIMLongitudinal.ladder_model(g, h)
    b4 = verified_ring_spectrum(m, 4)
    part8 = partial_ring_spectrum(m, 8; howmany = TwoLegTFIMLongitudinal.howmany_8)
    sb = coupled_seed_bounds(m, 4, β0; small = b4, large = part8)
    res = certified_gap_bound(sb.eps_s, sb.eps_t, β0)
    es8 = sort(vcat([vcat([fill(Float64(u), b.multiplicity) for u in b.upper]...)
        for b in part8]...))
    gap8 = es8[2] - es8[1]
    println("g=$(TwoLegTFIMLongitudinal.rat_str(g)), h=$(TwoLegTFIMLongitudinal.rat_str(h)), " *
        "beta0=$(TwoLegTFIMLongitudinal.rat_str(β0)): gap >= $(round(res.bound; digits=6)) " *
        "(Delta_8 = $(round(gap8; digits=4)))")
end
