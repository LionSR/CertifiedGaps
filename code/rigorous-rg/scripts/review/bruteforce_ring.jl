# Review script (independent of umps_moments_arb.jl; shares no code with it).
# EXACT brute force. The stored binary64 entries are dyadic rationals; with Ã_s = 2^K A_s integer,
# the full state vector ψ̃(s₁…s_N) = Tr(Ã_{s₁}⋯Ã_{s_N}) = 2^{NK} ψ is a vector of 3^N integers.
# The spin-1 Heisenberg ring H = Σ_j S_j·S_{j+1} is applied to the vector from its definition
# (S·S = S^zS^z + (S⁺S⁻ + S⁻S⁺)/2; the flip matrix element is √2·√2/2 = 1, so Hψ̃ is integer),
# and E = ⟨ψ̃|H|ψ̃⟩/⟨ψ̃|ψ̃⟩, var = ⟨Hψ̃|Hψ̃⟩/⟨ψ̃|ψ̃⟩ − E² are exact rationals (`BigInt`).
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/bruteforce_ring.jl \
#            FILE.json MOMENTS.json N [N ...]
# MOMENTS.json: an output of umps_moments_arb.jl for the same lengths; the script checks
# e_lo ≤ E ≤ e_hi and variance_lower ≤ var ≤ V by exact rational comparison.
using JSON3, Printf
const MPZ = Base.GMP.MPZ

"Integer matrices Ã[d] = 2^K A_s, d = 1, 2, 3 for s = d − 2, and K, from the triplets of the file."
function load(path)
    obj = JSON3.read(read(path, String))
    D = Int(obj.D)
    R = [zeros(Rational{BigInt}, D, D) for _ in 1:3]
    for (d, key) in enumerate((Symbol("-1"), Symbol("0"), Symbol("1")))
        for e in obj.A[key]
            R[d][Int(e[1]), Int(e[2])] += Rational{BigInt}(Float64(e[3]))   # exact
        end
    end
    den = lcm([denominator(x) for r in R for x in r])
    [BigInt.(r .* den) for r in R], den
end

"Sparse product M·A (M dense integer, A given by its nonzero triplets)."
function mulsp(M, nzA, D)
    out = [BigInt(0) for _ in 1:D, _ in 1:D]
    tmp = BigInt(0)
    for (j, k, v) in nzA, i in 1:D
        iszero(M[i, j]) && continue
        MPZ.mul!(tmp, M[i, j], v)
        MPZ.add!(out[i, k], tmp)
    end
    out
end

"All products Ã_{w₁}⋯Ã_{w_k}, indexed by the base-3 number of w (w₁ most significant) + 1."
function word_products(A, k)
    D = size(A[1], 1)
    nz = [[(i, j, a[i, j]) for i in 1:D, j in 1:D if !iszero(a[i, j])] for a in A]
    P = [copy(a) for a in A]
    for _ in 2:k
        P = [mulsp(P[i], nz[d], D) for i in eachindex(P) for d in 1:3]
    end
    P
end

"ψ̃ as a vector of length 3^N; index = base-3 number of (s₁+1, …, s_N+1), s₁ most significant."
function state(A, N)
    k = N ÷ 2
    L = word_products(A, k)
    R = k == N - k ? L : word_products(A, N - k)
    D = size(A[1], 1)
    nzL = [[(i, j, M[i, j]) for i in 1:D, j in 1:D if !iszero(M[i, j])] for M in L]
    nR = length(R)
    ψ = [BigInt(0) for _ in 1:length(L)*nR]
    tmp = BigInt(0)
    for a in eachindex(L), b in 1:nR
        Rb = R[b]
        acc = ψ[(a-1)*nR+b]
        for (i, j, v) in nzL[a]
            x = Rb[j, i]
            iszero(x) && continue
            MPZ.mul!(tmp, v, x)
            MPZ.add!(acc, tmp)
        end
    end
    ψ
end

"H ψ for H = Σ_{j=1}^N S_j·S_{j+1} (site N+1 = site 1), from the definition."
function applyH(ψ, N)
    out = [BigInt(0) for _ in eachindex(ψ)]
    pw = [3^(N - j) for j in 1:N]                 # weight of site j in the 0-based index
    for idx in 0:length(ψ)-1
        c = ψ[idx+1]
        iszero(c) && continue
        for j in 1:N
            l = j == N ? 1 : j + 1
            s = (idx ÷ pw[j]) % 3 - 1
            t = (idx ÷ pw[l]) % 3 - 1
            s * t == 1 && MPZ.add!(out[idx+1], c)
            s * t == -1 && MPZ.sub!(out[idx+1], c)
            # (S⁺_j S⁻_l)/2: ⟨s+1|S⁺|s⟩⟨t−1|S⁻|t⟩/2 = √2·√2/2 = 1 when allowed; same for S⁻_j S⁺_l
            (s < 1 && t > -1) && MPZ.add!(out[idx+pw[j]-pw[l]+1], c)
            (s > -1 && t < 1) && MPZ.add!(out[idx-pw[j]+pw[l]+1], c)
        end
    end
    out
end

function dot(a, b)
    acc, tmp = BigInt(0), BigInt(0)
    for i in eachindex(a)
        MPZ.mul!(tmp, a[i], b[i])
        MPZ.add!(acc, tmp)
    end
    acc
end

function pdec(s)
    s = String(s)
    f = length(split(s, ".")[2])
    (startswith(s, "-") ? -1 : 1) * parse(BigInt, replace(s, "-" => "", "." => "")) // big(10)^f
end

function main(args)
    A, den = load(args[1])
    println("D = ", size(A[1], 1), ", common denominator 2^", trailing_zeros(den))
    mom = JSON3.read(read(args[2], String))
    allok = true
    setprecision(BigFloat, 256)
    for N in parse.(Int, args[3:end])
        t = @elapsed begin
            ψ = state(A, N)
            Hψ = applyH(ψ, N)
            n = dot(ψ, ψ)
            E = dot(ψ, Hψ) // n
            var = dot(Hψ, Hψ) // n - E^2
        end
        r = mom.lengths[Symbol(N)]
        okE = pdec(r.e_lo) <= E <= pdec(r.e_hi)
        okV = pdec(r.variance_lower) <= var <= pdec(r.V)
        allok &= okE && okV
        @printf("N = %2d  E = %.30f  var = %.30e  (exact rationals, printed rounded)  %.0f s\n",
            N, BigFloat(E), BigFloat(var), t)
        println("        script: E ∈ [", r.e_lo, ", ", r.e_hi, "]  var ∈ [", r.variance_lower,
            ", ", r.V, "]   inside: E ", okE, ", var ", okV)
        println("        script balls: ", r.energy_ball, "  ", r.variance_ball)
        flush(stdout)
        ψ = Hψ = nothing
        GC.gc()
    end
    allok || error("MISMATCH")
    println("all inside")
end

main(ARGS)
