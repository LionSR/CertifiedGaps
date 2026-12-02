# Floating-point screening of complete n0 = 4 (L = 4, 8) seeds for the quantum Ashkin-Teller chain.
include(joinpath(@__DIR__, "..", "src", "AshkinTeller.jl"))
using .AshkinTeller
using CertifiedGaps.RingModels: is_frame_change, verify_rp
using CertifiedGaps.Recurrence: certified_gap_bound
using CertifiedGaps.VerifiedSpectra: ring_blocks
using Printf, LinearAlgebra

BLAS.set_num_threads(1)

function eig_blocks(model, L)
    out = NamedTuple{(:vals, :mult), Tuple{Vector{Float64}, Int}}[]
    ring_blocks(model, L; exact = false) do M, _, mult, _
        push!(out, (vals = eigvals(Symmetric(Matrix(M))), mult = mult))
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

# Exact frame change and RP sanity check
for λ in (1//4, 1//2, 1//1)
    mp = physical_ashkin_teller(λ, 2//1)
    mr = ashkin_teller(λ, 2//1)
    @assert is_frame_change(mp, mr, site_hadamard())
    @assert verify_rp(mr, ashkin_teller_rp(mr, λ))
    @assert verify_rp(mp, physical_ashkin_teller_rp(mp, λ))
end
println("Exact frame change and RP verified for λ ∈ {1/4, 1/2, 1}.")

βs = [k // 32 for k in 4:160]
grid = [
    (1//1, 3//1), (1//1, 5//2), (1//1, 2//1), (1//1, 7//4), (1//1, 3//2),
    (1//2, 3//1), (1//2, 5//2), (1//2, 2//1), (1//2, 7//4),
    (1//4, 3//1), (1//4, 5//2), (1//4, 2//1),
]

for (λ, g) in grid
    t0 = time()
    m = ashkin_teller(λ, g)
    b2 = eig_blocks(m, 2)
    b4 = eig_blocks(m, 4)
    b8 = eig_blocks(m, 8)
    best = (bound = 0.0, β = 0//1, εs = 1.0, εt = 1.0)
    min_εs = 1.0
    for β in βs
        βf = Float64(β)
        l4 = lZ(b4, βf); l8 = lZ(b8, βf); l8_2 = lZ(b8, 2βf)
        εs = 1.0 - exp(l8 - 2l4)
        εt = 1.0 - exp(l8_2 - 2l8)
        if εs < min_εs; min_εs = εs; end
        if 0 < εs < 0.25 && 0 < εt < 0.25
            r = certified_gap_bound(εs, εt, β)
            if r.bound !== nothing && r.bound > best.bound
                best = (bound = r.bound, β = β, εs = εs, εt = εt)
            end
        end
    end
    @printf("λ=%4s g=%4s | Δ2=%.4f Δ4=%.4f Δ8=%.4f | β=%7s εs=%.5f εt=%.5f bound=%.6f (%.1fs)\n",
        string(λ), string(g), gap_of(b2), gap_of(b4), gap_of(b8),
        string(best.β), best.εs, best.εt, best.bound, time() - t0)
end
