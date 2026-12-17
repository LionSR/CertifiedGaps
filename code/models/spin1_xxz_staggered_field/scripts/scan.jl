# Floating-point diagnostic scan of coupled half-length n₀ = 6 (L = 6 complete, L = 12 Lanczos)
# seeds and 12-site spectral gaps for the spin-1 XXZ chain in a staggered field across
# Δ ∈ {0, 1/2, 2, 3}. Diagnostic only; not a certificate.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_xxz_staggered_field/scripts/scan.jl [Δ h ...]
include(joinpath(@__DIR__, "..", "src", "SpinOneXXZStaggered.jl"))
using .SpinOneXXZStaggered, CertifiedGaps, LinearAlgebra, KrylovKit
using CertifiedGaps.VerifiedSpectra: ring_blocks
using CertifiedGaps.Recurrence: gap_bound

BLAS.set_num_threads(1)

function ring_spectrum_float(model, L)
    vals = Float64[]
    mults = Int[]
    ring_blocks(model, L; exact = false) do M, _, mult, _
        ev = eigvals(Symmetric(Matrix(M)))
        append!(vals, ev)
        append!(mults, fill(mult, length(ev)))
    end
    return vals, mults
end

function partial_spectrum_float(model, L; nev = RITZ_LEVELS)
    vals = Float64[]
    mults = Int[]
    nblk = 0
    maxdim = 0
    ring_blocks(model, L; exact = false, sparse = true) do M, _, mult, _
        nblk += 1
        d = size(M, 1)
        maxdim = max(maxdim, d)
        if d <= 1000
            ev = eigvals(Symmetric(Matrix(M)))
        else
            k = min(nev, d)
            v0 = [sin(1.234567 * i + 0.1) for i in 1:d]
            ev, _, _ = eigsolve(M, v0, k, :SR; issymmetric = true, tol = 1e-9, krylovdim = 32)
            ev = sort!(real.(ev))[1:k]
        end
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
        # Gapless XY (Δ = 0) + staggered field
        (0 // 1, 2 // 1), (0 // 1, 3 // 2), (0 // 1, 1 // 1), (0 // 1, 3 // 4),
        (0 // 1, 1 // 2), (0 // 1, 3 // 8),
        # Haldane regime (Δ = 1/2) + staggered field
        (1 // 2, 2 // 1), (1 // 2, 3 // 2), (1 // 2, 1 // 1), (1 // 2, 3 // 4),
        (1 // 2, 1 // 2),
        # Ising Néel regime (Δ = 2) + staggered field
        (2 // 1, 3 // 2), (2 // 1, 1 // 1), (2 // 1, 1 // 2), (2 // 1, 1 // 4),
        (2 // 1, 1 // 8), (2 // 1, 1 // 16),
        # Strong Ising Néel regime (Δ = 3) + staggered field
        (3 // 1, 1 // 1), (3 // 1, 1 // 2), (3 // 1, 1 // 4), (3 // 1, 1 // 8),
        (3 // 1, 1 // 16), (3 // 1, 1 // 32),
    ]
else
    iseven(length(ARGS)) || error("Pass pairs of Δ h")
    [(parse_rat(ARGS[i]), parse_rat(ARGS[i + 1])) for i in 1:2:length(ARGS)]
end

for (Δ, h) in candidates
    m = rotated_model(Δ, h)
    t = @elapsed begin
        v6, m6 = ring_spectrum_float(m, 6)
        v12, m12, nb12, md12 = partial_spectrum_float(m, 12)
    end
    ord = sortperm(v12)
    e0 = v12[ord[1]]
    e1 = m12[ord[1]] > 1 ? e0 : v12[ord[2]]
    gap12 = e1 - e0

    best_b = 0.0
    best_β = 0 // 1
    best_es = 1.0
    best_et = 1.0
    for num in 4:96
        β = num // 8
        b = Float64(β)
        lz6 = logZ(v6, m6, b)
        es = 1.0 - exp(logZ(v12, m12, b) - 2 * lz6)
        et = 1.0 - exp(logZ(v12, m12, 2b) - 4 * lz6)
        if 0 <= es < 0.5 && 0 <= et < 0.25
            gb = gap_bound(es, et, b)
            if gb !== nothing && gb > best_b
                best_b, best_β, best_es, best_et = gb, β, es, et
            end
        end
    end
    println("Δ=$Δ h=$h | blocks=$nb12 maxdim=$md12 ($(round(t; digits=1))s) | ",
        "gap12=$(round(gap12; digits=6)) | best β0=$best_β bound=$(round(best_b; digits=6)) ",
        "(es=$(round(best_es; sigdigits=4)), et=$(round(best_et; sigdigits=4)))")
    flush(stdout)
end
