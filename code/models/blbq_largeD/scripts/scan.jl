# Coupled n₀ = 6 Ritz diagnostic scan (L = 6 complete, L = 12 partial Ritz) and 12-site spectral
# gaps for the spin-1 BLBQ chain with single-ion anisotropy across Haldane (λ = 1/4, 1/2),
# Takhtajan-Babujian (λ = 1), and dimerized (λ = 2) biquadratic regimes. Diagnostic only.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/scripts/scan.jl
include(joinpath(@__DIR__, "..", "src", "SpinOneBLBQLargeD.jl"))
using .SpinOneBLBQLargeD, CertifiedGaps, LinearAlgebra
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.GapCertificates: coupled_seed_bounds
using CertifiedGaps.Recurrence: gap_bound

BLAS.set_num_threads(1)

candidates = [
    (1 // 4, 6 // 1), (1 // 4, 5 // 1), (1 // 4, 9 // 2), (1 // 4, 4 // 1),
    (1 // 2, 6 // 1), (1 // 2, 5 // 1), (1 // 2, 9 // 2), (1 // 2, 17 // 4),
    (1 // 1, 7 // 1), (1 // 1, 6 // 1), (1 // 1, 5 // 1),
    (1 // 1, 9 // 2), (1 // 1, 4 // 1),
    (2 // 1, 10 // 1), (2 // 1, 8 // 1), (2 // 1, 7 // 1),
    (2 // 1, 6 // 1), (2 // 1, 11 // 2),
]

for (lam, D) in candidates
    m = blbq_largeD_model(lam, D)
    t = @elapsed begin
        small = verified_ring_spectrum(m, 6)
        large = doubled_ring_bounds(lam, D)
    end
    lows = Float64[]
    for b in large
        for _ in 1:b.multiplicity
            append!(lows, b.upper)
        end
    end
    sort!(lows)
    gap12 = lows[2] - lows[1]

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 4:40
        β = num // 16
        s = coupled_seed_bounds(m, 6, β; small, large)
        es, et = Float64(s.eps_s), Float64(s.eps_t)
        if 0 <= es < 0.5 && 0 <= et < 0.25
            gb = gap_bound(es, et, Float64(β))
            if gb !== nothing && gb > best_b
                best_b, best_β, best_es, best_et = gb, β, es, et
            end
        end
    end
    println("lam=$lam D=$D | blocks=$(length(large)) ($(round(t; digits=1))s) | ",
        "gap12≈$(round(gap12; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
