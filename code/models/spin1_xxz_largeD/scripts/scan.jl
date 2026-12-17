#!/usr/bin/env julia
# Diagnostic scan over the canonical spin-1 XXZ-D parameter points (floating-point Ritz).

include(joinpath(@__DIR__, "..", "src", "SpinOneXXZLargeD.jl"))
using .SpinOneXXZLargeD
using CertifiedGaps, CertifiedGaps.VerifiedSpectra, CertifiedGaps.RitzBounds
using CertifiedGaps.GapCertificates: coupled_seed_bounds

for (Δ, D, β0) in SpinOneXXZLargeD.POINTS
    m = SpinOneXXZLargeD.ring_model(Δ, D)
    b6 = verified_ring_spectrum(m, 6)
    part12 = partial_ring_spectrum(m, 12;
        charges = SpinOneXXZLargeD.CHARGES_12, howmany = SpinOneXXZLargeD.howmany_12)
    sb = coupled_seed_bounds(m, 6, β0; small = b6, large = part12)
    res = certified_gap_bound(sb.eps_s, sb.eps_t, β0)
    es12 = sort(vcat([vcat([fill(Float64(u), b.multiplicity) for u in b.upper]...)
        for b in part12]...))
    gap12 = es12[2] - es12[1]
    println("Delta=$(SpinOneXXZLargeD.rat_str(Δ)), D=$(SpinOneXXZLargeD.rat_str(D)), " *
        "beta0=$(SpinOneXXZLargeD.rat_str(β0)): gap >= $(round(res.bound; digits=6)) " *
        "(Delta_12 = $(round(gap12; digits=4)))")
end
