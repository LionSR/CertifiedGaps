# Floating-point seed screening for the 3-state quantum Potts chain.
# Screens n0 = 4 (complete L = 4, 8) and coupled n0 = 6 (complete L = 6 + Ritz L = 12)
# across transverse fields g > 1 approaching the self-dual critical point g_c = 1.
include(joinpath(@__DIR__, "..", "src", "Potts3.jl"))
using .Potts3
using CertifiedGaps.Recurrence: certified_gap_bound
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: partial_ring_spectrum
using Printf, LinearAlgebra

BLAS.set_num_threads(1)

function logZ_from_blocks(blocks, β)
    E0 = minimum(b -> b.E0, blocks)
    s = 0.0
    for b in blocks
        for e in b.vals
            s += b.mult * exp(-β * (e - E0))
        end
    end
    return -β * E0 + log(s)
end

function float_blocks(model, L)
    spec = verified_ring_spectrum(model, L)
    return [(E0 = minimum(b.centers), vals = b.centers, mult = b.multiplicity) for b in spec]
end

function best_complete_seed(b_n, b_2n, βs)
    best = (bound = 0.0, β = 0//1, εs = 1.0, εt = 1.0)
    for β in βs
        βf = Float64(β)
        lZn = logZ_from_blocks(b_n, βf)
        lZ2n = logZ_from_blocks(b_2n, βf)
        lZ2n_2b = logZ_from_blocks(b_2n, 2βf)
        εs = 1.0 - exp(lZ2n - 2lZn)
        εt = 1.0 - exp(lZ2n_2b - 2lZ2n)
        if 0 < εs < 0.25 && 0 < εt < 0.25
            res = certified_gap_bound(εs, εt, β)
            if res.bound !== nothing && res.bound > best.bound
                best = (bound = res.bound, β = β, εs = εs, εt = εt)
            end
        end
    end
    return best
end

function best_coupled_seed(b_n, p_2n, βs)
    b2 = [(E0 = minimum(b.upper), vals = Float64.(b.upper), mult = b.multiplicity) for b in p_2n]
    best = (bound = 0.0, β = 0//1, εs = 1.0, εt = 1.0)
    for β in βs
        βf = Float64(β)
        lZn = logZ_from_blocks(b_n, βf)
        lZ2n = logZ_from_blocks(b2, βf)
        lZ2n_2b = logZ_from_blocks(b2, 2βf)
        εs = 1.0 - exp(lZ2n - 2lZn)
        εt = 1.0 - exp(lZ2n_2b - 4lZn)
        if 0 < εs < 0.25 && 0 < εt < 0.25
            res = certified_gap_bound(εs, εt, β)
            if res.bound !== nothing && res.bound > best.bound
                best = (bound = res.bound, β = β, εs = εs, εt = εt)
            end
        end
    end
    return best
end

function ring_gap(blocks)
    all_e = Float64[]
    for b in blocks
        for e in b.vals, _ in 1:b.mult
            push!(all_e, e)
        end
    end
    sort!(all_e)
    return all_e[2] - all_e[1]
end

# Quick check of RP identity first
mtest = potts3(2//1)
rp = potts3_rp(mtest)
println("RP verified exactly: $(length(rp.factors)) factors, weights = $(rp.weights)")

gs = [3//1, 2//1, 3//2, 5//4, 6//5, 7//6, 9//8]
βs = [k // 16 for k in 4:160]

println("\n=== Complete n0 = 4 (L = 4, 8) scan ===")
for g in gs
    m = potts3(g)
    b2 = float_blocks(m, 2)
    b4 = float_blocks(m, 4)
    b8 = float_blocks(m, 8)
    best = best_complete_seed(b4, b8, βs)
    @printf("g = %5s | gap(L=2)=%.4f gap(L=4)=%.4f gap(L=8)=%.4f | best n0=4: ",
        string(g), ring_gap(b2), ring_gap(b4), ring_gap(b8))
    @printf("β=%6s εs=%.5f εt=%.5f bound=%.6f\n", string(best.β), best.εs, best.εt, best.bound)
end

println("\n=== Coupled n0 = 6 (L = 6 complete, L = 12 Ritz, 6 levels/block) scan ===")
for g in gs
    t0 = time()
    m = potts3(g)
    b6 = float_blocks(m, 6)
    p12 = partial_ring_spectrum(m, 12; howmany = _ -> 6, dense_max = 1000, tol = 1e-8,
        krylovdim = 32)
    best = best_coupled_seed(b6, p12, βs)
    b12 = [(E0 = minimum(b.upper), vals = Float64.(b.upper), mult = b.multiplicity) for b in p12]
    @printf("g = %5s | gap(L=12)=%.4f | best n0=6: β=%6s εs=%.5f εt=%.5f bound=%.6f (%.1fs)\n",
        string(g), ring_gap(b12), string(best.β), best.εs, best.εt, best.bound, time() - t0)
end
