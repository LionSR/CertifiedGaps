#!/usr/bin/env julia
# Floating-point screening scan over (Delta, Jperp, beta0) at n0 = 4 rungs (diagnostic only).

include(joinpath(@__DIR__, "..", "src", "XXZLadder.jl"))
using .XXZLadder
using CertifiedGaps, CertifiedGaps.VerifiedSpectra

function logZ(E::Vector{Float64}, β::Float64)
    e0 = minimum(E)
    return -β * e0 + log(sum(exp(-β * (e - e0)) for e in E))
end

for (Δ, J, n0, β0) in XXZLadder.POINTS
    m = XXZLadder.ladder_model(Δ, J)
    E4 = sort(float_ring_spectrum(m, n0).E)
    E8 = sort(float_ring_spectrum(m, 2 * n0).E)
    β = Float64(β0)
    es = -expm1(logZ(E8, β) - 2 * logZ(E4, β))
    et = -expm1(logZ(E8, 2 * β) - 2 * logZ(E8, β))
    res = certified_gap_bound(es, et, β)
    gap8 = E8[2] - E8[1]
    println("Delta=$(XXZLadder.rat_str(Δ)), Jperp=$(XXZLadder.rat_str(J)), " *
        "beta0=$(XXZLadder.rat_str(β0)): gap >= $(round(res.bound; digits=6)) " *
        "(Delta_8 = $(round(gap8; digits=4)))")
end
