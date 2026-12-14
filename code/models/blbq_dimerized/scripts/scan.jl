# Floating-point diagnostic scan of n₀ = 2 cell (L = 2, 4 cells; N = 4, 8 spins) seeds and
# 4-cell (8-spin) spectral gaps for the dimerized spin-1 BLBQ chain across λ ∈ {1/4, 1/2, 1, 2}.
# Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_dimerized/scripts/scan.jl [λ δ ...]
include(joinpath(@__DIR__, "..", "src", "BLBQDimerized.jl"))
using .BLBQDimerized, CertifiedGaps, LinearAlgebra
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

function parse_rat(s::AbstractString)
    parts = split(s, '/')
    length(parts) == 1 && return parse(Int, parts[1]) // 1
    length(parts) == 2 && return parse(Int, parts[1]) // parse(Int, parts[2])
    error("Invalid rational: $s")
end

candidates = if isempty(ARGS)
    [
        # Haldane regime λ = 1/4, 1/2
        (1 // 4, 9 // 10), (1 // 4, 4 // 5), (1 // 4, 3 // 4), (1 // 4, 7 // 10),
        (1 // 4, 3 // 5),
        (1 // 2, 9 // 10), (1 // 2, 4 // 5), (1 // 2, 3 // 4), (1 // 2, 7 // 10),
        (1 // 2, 3 // 5), (1 // 2, 11 // 20),
        # Takhtajan-Babujian critical point λ = 1
        (1 // 1, 9 // 10), (1 // 1, 4 // 5), (1 // 1, 7 // 10), (1 // 1, 3 // 5),
        (1 // 1, 11 // 20), (1 // 1, 1 // 2), (1 // 1, 9 // 20),
        # Spontaneously dimerized regime λ = 2
        (2 // 1, 9 // 10), (2 // 1, 4 // 5), (2 // 1, 7 // 10), (2 // 1, 3 // 5),
        (2 // 1, 1 // 2), (2 // 1, 9 // 20), (2 // 1, 2 // 5),
    ]
else
    iseven(length(ARGS)) || error("Pass pairs of λ δ")
    [(parse_rat(ARGS[i]), parse_rat(ARGS[i + 1])) for i in 1:2:length(ARGS)]
end

for (λ, δ) in candidates
    m = dimer_model(λ, δ)
    t = @elapsed begin
        v2, m2, nb2, md2 = ring_spectrum_float(m, 2)
        v4, m4, nb4, md4 = ring_spectrum_float(m, 4)
    end
    ord = sortperm(v4)
    e0 = v4[ord[1]]
    e1 = m4[ord[1]] > 1 ? e0 : v4[ord[2]]
    gap4 = e1 - e0

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 4:64
        β = num // 16
        b = Float64(β)
        es = 1.0 - exp(logZ(v4, m4, b) - 2 * logZ(v2, m2, b))
        et = 1.0 - exp(logZ(v4, m4, 2b) - 2 * logZ(v4, m4, b))
        if 0 <= es < 0.5 && 0 <= et < 0.25
            gb = gap_bound(es, et, b)
            if gb !== nothing && gb > best_b
                best_b, best_β, best_es, best_et = gb, β, es, et
            end
        end
    end
    println("λ=$λ δ=$δ | blocks=$nb4 maxdim=$md4 ($(round(t; digits=1))s) | ",
        "gap4=$(round(gap4; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
