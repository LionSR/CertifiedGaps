# Floating-point screening of complete n0 = 8 (L = 8, 16) seeds for the spin-1/2 XXZ chain
# in a staggered field across easy-plane (Δ = 1/2) and easy-axis (Δ = 2, 3) regimes.
include(joinpath(@__DIR__, "..", "src", "XXZStaggered.jl"))
using .XXZStaggered
using CertifiedGaps.RingModels: cell_model, is_frame_change, verify_rp
using CertifiedGaps.Recurrence: certified_gap_bound
using CertifiedGaps.VerifiedSpectra: ring_blocks
using Printf, LinearAlgebra

BLAS.set_num_threads(1)

function eig_blocks(model, L)
    cell = cell_model(model, BLOCKING.cell; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
    out = NamedTuple{(:vals, :mult), Tuple{Vector{Float64}, Int}}[]
    ring_blocks(cell, L ÷ 2; exact = false) do M, _, mult, _
        push!(out, (vals = eigvals(Hermitian(Matrix(M))), mult = mult))
    end
    return out
end

function lZ(bs, β)
    E0 = minimum(b -> b.vals[1], bs)
    s = sum(b.mult * sum(e -> exp(-β * (e - E0)), b.vals) for b in bs)
    return -β * E0 + log(s)
end

function gap_of(bs)
    es = sort(vcat([repeat(b.vals, b.mult) for b in bs]...))
    return es[2] - es[1]
end

# Exact 2-site cell frame change and RP verification
Ucell = kron(U_ODD, I2)
for Δ in (1//2, 2//1, 3//1)
    mp = physical_cell_model(Δ, 1//2)
    mr = site_model(Δ, 1//2)
    mrc = cell_model(mr, 2; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
    @assert is_frame_change(mp, mrc, Ucell)
    @assert verify_rp(mr, site_rp(mr, Δ))
end
println("Exact cell frame change and RP verified for Δ ∈ {1/2, 2, 3}.")

βs = [k // 8 for k in 8:120]
grid = [
    (1//2, 1//1), (1//2, 1//2), (1//2, 1//4),
    (2//1, 1//1), (2//1, 1//2), (2//1, 1//4), (2//1, 1//8),
    (3//1, 1//1), (3//1, 1//2), (3//1, 1//4), (3//1, 1//8),
]

for (Δ, h) in grid
    t0 = time()
    m = site_model(Δ, h)
    b4 = eig_blocks(m, 4)
    b6 = eig_blocks(m, 6)
    b8 = eig_blocks(m, 8)
    b16 = eig_blocks(m, 16)
    best = (bound = 0.0, β = 0//1, εs = 1.0, εt = 1.0)
    for β in βs
        βf = Float64(β)
        l8 = lZ(b8, βf); l16 = lZ(b16, βf); l16_2 = lZ(b16, 2βf)
        εs = 1.0 - exp(l16 - 2l8)
        εt = 1.0 - exp(l16_2 - 2l16)
        if 0 < εs < 0.25 && 0 < εt < 0.25
            r = certified_gap_bound(εs, εt, β)
            if r.bound !== nothing && r.bound > best.bound
                best = (bound = r.bound, β = β, εs = εs, εt = εt)
            end
        end
    end
    @printf("Δ=%4s h=%4s | Δ4=%.4f Δ6=%.4f Δ8=%.4f Δ16=%.4f | ",
        string(Δ), string(h), gap_of(b4), gap_of(b6), gap_of(b8), gap_of(b16))
    @printf("β=%6s εs=%.5f εt=%.5f bound=%.6f (%.1fs)\n",
        string(best.β), best.εs, best.εt, best.bound, time() - t0)
end
