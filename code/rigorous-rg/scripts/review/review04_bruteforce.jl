# Review 04: brute-force check of biquadratic_moments_arb.jl, string_order_arb.jl and
# energy_density_arb.jl on short rings. Shares no code with the scripts under review (it does
# use the JSON3 parser to read the tensor file).
#
# The stored binary64 entries are dyadic rationals; with Ã_s = 2^K A_s integer, the state vector
# ψ̃(s₁…s_N) = Tr(Ã_{s₁}⋯Ã_{s_N}) is a vector of 3^N integers. Operators are applied to the
# vector from their definitions:
#   X = S·S on two spins 1 is built as  X = SWAP − 3 P₀,  P₀ the projector on the singlet
#   (|1,−1⟩ − |0,0⟩ + |−1,1⟩)/√3  (eigenvalues 1, −1, −2 on total spin 2, 1, 0); this is not how
#   the scripts under review build it (they use S^zS^z + (S⁺S⁻ + S⁻S⁺)/2).
#   H = Σ_j X_{j,j+1},  B = Σ_j X_{j,j+1}²  (periodic),  H^λ = H − B/M.
# Exact (BigInt/Rational) mode, N ≤ 10 or so:
#   E_λ = (⟨H⟩ − ⟨B⟩/M),  var_λ = ⟨(H − B/M)²⟩ − E_λ²,
#   C_zz = ⟨S^z_1 S^z_{1+N/2}⟩,  C_str = −⟨S^z_1 Π_{1<k<1+N/2} (−1)^{S^z_k} S^z_{1+N/2}⟩,
#   energy per site ⟨H⟩/N.
# Float64 mode (`--float`, larger N): the same quantities in binary64, a diagnostic only.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/review04_bruteforce.jl \
#          [--float] FILE.json CHECKDIR N [N ...]
# CHECKDIR holds outputs of the scripts under review for the same tensor file, named
#   biq_M<M>.json (biquadratic_moments_arb.jl), string.json (string_order_arb.jl),
#   density.json (energy_density_arb.jl); every file present is compared.
using JSON3, Printf, LinearAlgebra

const QQ = Rational{BigInt}

function load_tensor(path)
    obj = JSON3.read(read(path, String))
    D = Int(obj.D)
    R = [zeros(QQ, D, D) for _ in 1:3]
    for (d, key) in enumerate((Symbol("-1"), Symbol("0"), Symbol("1")))   # d − 2 = S^z
        for e in obj.A[key]
            R[d][Int(e[1]), Int(e[2])] += QQ(Float64(e[3]))               # exact
        end
    end
    R
end

"All products A_{d₁}⋯A_{d_k}, first site most significant in the (0-based) index."
function word_products(A, k)
    P = [Matrix{eltype(A[1])}(I, size(A[1])...)]
    for _ in 1:k
        P = [p * A[d] for p in P for d in 1:3]
    end
    P
end

"State vector, 0-based configuration index Σ_j (d_j − 1) 3^{N−j}."
function state_vector(A, N)
    h = N ÷ 2
    Lp, Rp = word_products(A, h), word_products(A, N - h)
    T = eltype(A[1])
    ψ = Vector{T}(undef, 3^N)
    nR = length(Rp)
    Rt = [permutedims(r) for r in Rp]
    Threads.@threads for iL in eachindex(Lp)
        l = Lp[iL]
        nz = findall(!iszero, l)
        for iR in 1:nR
            r = Rt[iR]
            acc = zero(T)
            for t in nz
                acc += l[t] * r[t]
            end
            ψ[(iL-1)*nR+iR] = acc
        end
    end
    ψ
end

"The 9×9 integer matrix of X = SWAP − 3 P₀ in the basis index 3 a + b (a, b ∈ 0:2, S^z = a − 1)."
function exchange_matrix()
    X = zeros(Int, 9, 9)
    for a in 0:2, b in 0:2
        X[3b+a+1, 3a+b+1] += 1                      # SWAP
    end
    v = zeros(Int, 9)                               # √3 × singlet
    v[3*2+0+1] = 1; v[3*1+1+1] = -1; v[3*0+2+1] = 1
    X .- v * v'
end

digit(c, j, N) = (c ÷ 3^(N - j)) % 3                # d_j − 1 of the 0-based index c

"Σ_j O_{j,j+1} ψ on the ring (O a 9×9 integer matrix)."
function apply_ring(O, ψ, N)
    out = zero(ψ)
    for j in 1:N
        k = j == N ? 1 : j + 1
        pj, pk = 3^(N - j), 3^(N - k)
        for c in 0:length(ψ)-1
            x = ψ[c+1]
            iszero(x) && continue
            a, b = digit(c, j, N), digit(c, k, N)
            base = c - a * pj - b * pk
            col = 3a + b + 1
            for ap in 0:2, bp in 0:2
                o = O[3ap+bp+1, col]
                o == 0 && continue
                out[base+ap*pj+bp*pk+1] += o * x
            end
        end
    end
    out
end

function diag_expectations(ψ, N)
    r = N ÷ 2
    zz, st, n = zero(eltype(ψ)), zero(eltype(ψ)), zero(eltype(ψ))
    for c in 0:length(ψ)-1
        w = ψ[c+1]^2
        n += w
        s1, s2 = digit(c, 1, N) - 1, digit(c, 1 + r, N) - 1
        (s1 == 0 || s2 == 0) && continue
        par = 1
        for k in 2:r
            digit(c, k, N) != 1 && (par = -par)     # (−1)^{S^z} = −1 for S^z = ±1
        end
        zz += s1 * s2 * w
        st -= s1 * s2 * par * w
    end
    zz / n, st / n
end

dec(s) = parse(BigInt, replace(s, "." => "", "-" => "")) * (startswith(s, "-") ? -1 : 1) //
         big(10)^(length(s) - findfirst('.', s))

function main(args)
    float = "--float" in args
    args = filter(!=("--float"), args)
    path, dir = args[1], args[2]
    Ns = parse.(Int, args[3:end])
    Aq = load_tensor(path)
    den = lcm([denominator(x) for a in Aq for x in a])
    A = float ? [Float64.(a) for a in Aq] : [BigInt.(a .* den) for a in Aq]
    X = exchange_matrix()
    @assert X == X' && (X - I) * (X + I) * (X + 2I) == zeros(Int, 9, 9)
    @assert tr(X) == 5 - 3 - 2
    X2 = X * X
    allok = true
    report(name, ok) = (allok &= ok; println("    ", ok ? "inside " : "OUTSIDE ", name))
    inside(lo, x, hi; tol=0) = float ? (Float64(lo) - tol <= x <= Float64(hi) + tol) :
                               (lo <= x <= hi)
    for N in Ns
        t0 = time()
        ψ = state_vector(A, N)
        Hψ, Bψ = apply_ring(X, ψ, N), apply_ring(X2, ψ, N)
        n = dot(ψ, ψ)
        cv(x) = float ? x : QQ(x)
        a, b = cv(dot(ψ, Hψ)) / n, cv(dot(ψ, Bψ)) / n
        hh, hb, bb = cv(dot(Hψ, Hψ)) / n, cv(dot(Hψ, Bψ)) / n, cv(dot(Bψ, Bψ)) / n
        zz, st = diag_expectations(ψ, N)
        @printf("N = %d (%s, %.1f s): <H> = %.13f, <B>/N = %.13f, var(H) = %.6e\n", N,
            float ? "binary64" : "exact", time() - t0, Float64(a), Float64(b / N),
            Float64(hh - a^2))
        @printf("    <H>/N = %.15f, C_zz(N/2) = %.13f, C_str(N/2) = %.13f\n", Float64(a / N),
            Float64(zz), Float64(st))
        for f in readdir(dir)
            m = match(r"^biq_M(\d+)\.json$", f)
            m === nothing && continue
            M = parse(BigInt, m[1])
            obj = JSON3.read(read(joinpath(dir, f), String))
            haskey(obj.lengths, Symbol(N)) || continue
            row = obj.lengths[Symbol(N)]
            Mx = float ? Float64(M) : M
            E = a - b / Mx
            var = hh - 2hb / Mx + bb / Mx^2 - E^2
            @printf("  M = %s: E = %.13f, var = %.10e\n", M, Float64(E), Float64(var))
            report("[e_lo, e_hi] = [$(row.e_lo), $(row.e_hi)]",
                inside(dec(row.e_lo), E, dec(row.e_hi); tol=1e-9))
            report("[variance_lower, V] = [$(row.variance_lower), $(row.V)]",
                inside(dec(row.variance_lower), var, dec(row.V); tol=1e-7 * abs(var) + 1e-9))
        end
        f = joinpath(dir, "string.json")
        if isfile(f) && haskey(JSON3.read(read(f, String)).lengths, Symbol(N))
            row = JSON3.read(read(f, String)).lengths[Symbol(N)]
            @assert Int(row.r) == N ÷ 2
            report("zz [$(row.zz_lo), $(row.zz_hi)]",
                inside(dec(row.zz_lo), zz, dec(row.zz_hi); tol=1e-11))
            report("string [$(row.string_lo), $(row.string_hi)]",
                inside(dec(row.string_lo), st, dec(row.string_hi); tol=1e-11))
        end
        f = joinpath(dir, "density.json")
        if isfile(f) && ispow2(N) &&
           haskey(JSON3.read(read(f, String)).log2_lengths, Symbol(trailing_zeros(N)))
            row = JSON3.read(read(f, String)).log2_lengths[Symbol(trailing_zeros(N))]
            report("energy per site [$(row.per_site_lo), $(row.per_site_hi)]",
                inside(dec(row.per_site_lo), a / N, dec(row.per_site_hi); tol=1e-11))
        end
    end
    println(allok ? "ALL COMPARISONS PASS" : "SOME COMPARISON FAILED")
    allok || exit(1)
end

main(ARGS)
