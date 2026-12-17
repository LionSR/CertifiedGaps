# Floating-point + rigorous Ritz diagnostic scan of coupled n₀ = 4 seeds (L = 4 complete,
# L = 8 partial Ritz) and 8-site spectral gaps for the 5-state quantum Potts chain.
# Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/scripts/scan.jl
include(joinpath(@__DIR__, "..", "src", "Potts5.jl"))
using .Potts5, CertifiedGaps, LinearAlgebra
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.GapCertificates: coupled_seed_bounds
using CertifiedGaps.Recurrence: gap_bound

BLAS.set_num_threads(1)

candidates = [4 // 1, 7 // 2, 3 // 1, 5 // 2, 9 // 4, 2 // 1, 15 // 8, 7 // 4]

for g in candidates
    m = dual_model(g)
    t = @elapsed begin
        small = verified_ring_spectrum(m, 4)
        large = doubled_ring_bounds(g)
    end
    # 8-site gap estimate from the lowest Ritz upper bounds
    lows = Float64[]
    for b in large
        for _ in 1:b.multiplicity
            append!(lows, b.upper)
        end
    end
    sort!(lows)
    gap8 = lows[2] - lows[1]

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 10:64
        β = num // 32
        s = coupled_seed_bounds(m, 4, β; small, large)
        es, et = Float64(s.eps_s), Float64(s.eps_t)
        if 0 <= es < 0.5 && 0 <= et < 0.25
            gb = gap_bound(es, et, Float64(β))
            if gb !== nothing && gb > best_b
                best_b, best_β, best_es, best_et = gb, β, es, et
            end
        end
    end
    println("g=$g | blocks=$(length(large)) ($(round(t; digits=1))s) | ",
        "gap8≈$(round(gap8; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
