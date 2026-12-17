# Floating-point diagnostic scan of n₀ = 4 rung (L = 4, 8; N = 8, 16 spins) seeds and 8-rung
# spectral gaps for the frustrated two-leg TFIM ladder across J_× ∈ [-1, 1].
# Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_two_leg_tfim/scripts/scan.jl [Jx g ...]
include(joinpath(@__DIR__, "..", "src", "FrustratedTwoLegTFIM.jl"))
using .FrustratedTwoLegTFIM, CertifiedGaps, LinearAlgebra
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
        (-1 // 1, 5 // 1), (-1 // 1, 4 // 1), (-1 // 1, 7 // 2), (-1 // 1, 13 // 4),
        (-1 // 1, 3 // 1), (-1 // 1, 5 // 2),
        (-1 // 2, 4 // 1), (-1 // 2, 3 // 1), (-1 // 2, 5 // 2), (-1 // 2, 9 // 4),
        (-1 // 2, 2 // 1),
        (-1 // 4, 4 // 1), (-1 // 4, 3 // 1), (-1 // 4, 5 // 2), (-1 // 4, 9 // 4),
        (1 // 2, 5 // 1), (1 // 2, 9 // 2), (1 // 2, 4 // 1), (1 // 2, 15 // 4),
        (1 // 2, 7 // 2),
        (1 // 1, 6 // 1), (1 // 1, 11 // 2), (1 // 1, 5 // 1), (1 // 1, 9 // 2),
    ]
else
    iseven(length(ARGS)) || error("Pass pairs of Jx g")
    [(parse_rat(ARGS[i]), parse_rat(ARGS[i + 1])) for i in 1:2:length(ARGS)]
end

for (Jx, g) in candidates
    m = hadamard_model(Jx, g)
    t = @elapsed begin
        v4, m4, nb4, md4 = ring_spectrum_float(m, 4)
        v8, m8, nb8, md8 = ring_spectrum_float(m, 8)
    end
    ord = sortperm(v8)
    e0 = v8[ord[1]]
    e1 = m8[ord[1]] > 1 ? e0 : v8[ord[2]]
    gap8 = e1 - e0

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 4:48
        β = num // 16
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
    println("Jx=$Jx g=$g | blocks=$nb8 maxdim=$md8 ($(round(t; digits=1))s) | ",
        "gap8=$(round(gap8; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
