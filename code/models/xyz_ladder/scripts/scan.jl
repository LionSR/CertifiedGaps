# Floating-point diagnostic scan of n₀ = 4 (L = 4, 8) seeds and 8-rung spectral gaps for the
# two-leg spin-1/2 XYZ ladder at (J_x, J_y) = (1, 1/2). Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_ladder/scripts/scan.jl
include(joinpath(@__DIR__, "..", "src", "XYZLadder.jl"))
using .XYZLadder, CertifiedGaps, LinearAlgebra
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
        ev = eigvals(Symmetric(Matrix(M)))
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
    (0 // 1, 4 // 1), (0 // 1, 7 // 2), (0 // 1, 3 // 1),
    (0 // 1, 5 // 2), (0 // 1, 2 // 1), (0 // 1, 15 // 8),
    (1 // 4, 4 // 1), (1 // 4, 7 // 2), (1 // 4, 3 // 1),
    (1 // 4, 5 // 2), (1 // 4, 2 // 1), (1 // 4, 15 // 8),
    (3 // 2, 4 // 1), (3 // 2, 7 // 2), (3 // 2, 3 // 1), (3 // 2, 11 // 4),
]

for (Jz, Jp) in candidates
    m = xyz_ladder(Jz, Jp)
    t = @elapsed begin
        v4, m4, nb4, md4 = ring_spectrum_float(m, 4)
        v8, m8, nb8, md8 = ring_spectrum_float(m, 8)
    end
    # 8-rung gap estimate
    ord = sortperm(v8)
    e0 = v8[ord[1]]
    e1 = m8[ord[1]] > 1 ? e0 : v8[ord[2]]
    gap8 = e1 - e0

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 8:80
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
    println("Jz=$Jz Jp=$Jp | blocks=$nb8 maxdim=$md8 ($(round(t; digits=1))s) | ",
        "gap8=$(round(gap8; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
