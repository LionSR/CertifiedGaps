# Floating-point diagnostic scan of n₀ = 4 cell (L = 4, 8; N = 8, 16 spins) seeds and 16-spin
# spectral gaps for the dimerized spin-1/2 Heisenberg chain in a staggered field.
# Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/dimerized_heisenberg_staggered/scripts/scan.jl
include(joinpath(@__DIR__, "..", "src", "DimerizedHeisenbergStaggered.jl"))
using .DimerizedHeisenbergStaggered, CertifiedGaps, LinearAlgebra
using CertifiedGaps.VerifiedSpectra: ring_blocks
using CertifiedGaps.Recurrence: gap_bound

BLAS.set_num_threads(1)

function ring_spectrum_float(model, L)
    vals = Float64[]
    mults = Int[]
    maxdim = 0
    nblk = 0
    ring_blocks(model, L; exact = false) do M, _, mult, _
        nblk += 1
        maxdim = max(maxdim, size(M, 1))
        ev = eigvals(Hermitian(Matrix(M)))
        append!(vals, ev)
        append!(mults, fill(mult, length(ev)))
    end
    return vals, mults, nblk, maxdim
end

function logZ(vals, mults, β)
    e0 = minimum(vals)
    s = sum(mults[i] * exp(-β * (vals[i] - e0)) for i in eachindex(vals))
    return -β * e0 + log(s)
end

candidates = [
    (1 // 10, 1 // 2), (1 // 10, 1 // 4), (1 // 10, 3 // 20), (1 // 10, 1 // 10),
    (1 // 5, 1 // 2), (1 // 5, 1 // 4), (1 // 5, 3 // 20), (1 // 5, 1 // 10), (1 // 5, 1 // 20),
    (3 // 10, 1 // 2), (3 // 10, 1 // 4), (3 // 10, 1 // 10),
    (1 // 2, 1 // 2), (1 // 2, 1 // 4), (1 // 2, 1 // 10),
]

for (δ, h) in candidates
    m = rotated_model(δ, h)
    t = @elapsed begin
        v4, m4, nb4, md4 = ring_spectrum_float(m, 4)
        v8, m8, nb8, md8 = ring_spectrum_float(m, 8)
    end
    ord = sortperm(v8)
    e0 = v8[ord[1]]
    e1 = m8[ord[1]] > 1 ? e0 : v8[ord[2]]
    gap16 = e1 - e0

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 12:88
        β = num // 8
        b = Float64(β)
        es = 1.0 - exp(logZ(v8, m8, b) - 2 * logZ(v4, m4, b))
        et = 1.0 - exp(logZ(v8, m8, 2b) - 2 * logZ(v8, m8, b))
        if 0 <= es < 0.5 && 0 <= et < 0.25
            gb = gap_bound(es, et, b)
            if gb !== nothing && gb > best_b
                best_b, best_β, best_es, best_et = gb, β, es, et
            end
        end
    end
    println("delta=$δ h=$h | blocks=$nb8 maxdim=$md8 ($(round(t; digits=1))s) | ",
        "gap16=$(round(gap16; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
