# Floating-point diagnostic (not a certificate: Float64 / BigFloat arithmetic without rounding
# control) for the two-purity doubling criterion applied to a two-dimensional CLASSICAL model.
#
# Model: nearest-neighbor Ising model on an L × M torus (L sites per row, M rows), weight
# exp(K Σ_<ij> s_i s_j + h Σ_i s_i). Z(L, M) = Tr T_L^M with the symmetric row transfer matrix
# T_L = D^{1/2} W D^{1/2}, D(s) = exp(K Σ_i s_i s_{i+1} + h Σ_i s_i),
# W = ⊗_i [e^K e^-K; e^-K e^K].
# For K > 0 the matrix W, hence T_L, is positive definite, so E_i(L) = −log λ_i(T_L) is a real
# "spectrum" and Z(L, M) = Σ_i exp(−M E_i(L)): the row count M plays the role of β.
#
# Purities (L ↔ n, M ↔ β in the notation of AGENTS.md):
#     Pₛ(L, M) = Z(2L, M) / Z(L, M)²      seed defect εₛ = 1 − Pₛ(L₀, M₀)
#     P_τ(L, M) = Z(L, 2M) / Z(L, M)²      seed defect εₜ = 1 − P_τ(2L₀, M₀)
# so a seed needs the three tori L₀×M₀, 2L₀×M₀ and 2L₀×2M₀.
# `certified_gap_bound(εₛ, εₜ, M₀)` then returns the candidate mass m_cert:
# log(λ₀/λ₁)(T_L) > m_cert for all even L ≥ L₀ (see
# supplementary/rigorous-rg/classical-2d-doubling.md for the statement and its status). The
# recurrence itself is evaluated rigorously, but its inputs here are floating-point numbers, so
# NOTHING printed by this script is certified.
#
# Two evaluations of Z:
#   * any field: Tr T_w^M = Σ_s ⟨s|T_w^M|s⟩ over one representative s per translation orbit,
#     with ⟨s|T^{a+b}|s⟩ = ⟨T^a s, T^b s⟩ (widths w ≤ `wmax`);
#   * zero field: Kaufman's closed formula for the finite torus (BigFloat), validated against
#     the first method, which reaches sizes far beyond the transfer matrix.
#
# Usage (from the repository root):
#   OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#       code/rigorous-rg/scripts/torus_doubling_ising.jl [wmax=14] [Mmax=64]
using LinearAlgebra, Printf, Random, Logging
using KrylovKit: eigsolve
using CertifiedGaps: certified_gap_bound

const KC = log(1 + sqrt(2)) / 2

# ---------------------------------------------------------------------------------------------
# Transfer-matrix traces
# ---------------------------------------------------------------------------------------------

"Square root of the diagonal row weight D(s) for all 2^w row configurations (periodic row)."
function sqrt_row_weight(w, K, h)
    d = Vector{Float64}(undef, 1 << w)
    for c in 0:(1 << w) - 1
        e = 0.0
        for i in 0:w-1
            si = 1 - 2 * ((c >> i) & 1)
            sj = 1 - 2 * ((c >> mod(i + 1, w)) & 1)
            e += K * si * sj + h * si
        end
        d[c + 1] = exp(e / 2)
    end
    d
end

"In place v ← T v with T = D^{1/2} W D^{1/2}; `d` is `sqrt_row_weight`."
function apply_T!(v, d, w, K)
    a, b = exp(K), exp(-K)
    v .*= d
    @inbounds for i in 0:w-1
        bit = 1 << i
        for c in 0:(1 << w) - 1
            if c & bit == 0
                x, y = v[c + 1], v[c + bit + 1]
                v[c + 1] = a * x + b * y
                v[c + bit + 1] = b * x + a * y
            end
        end
    end
    v .*= d
    v
end

"Translation-orbit representatives (smallest rotation) of w-bit strings with orbit sizes."
function necklaces(w)
    mask = (1 << w) - 1
    reps = Tuple{Int,Int}[]
    for c in 0:mask
        x, size, ismin = c, 0, true
        for _ in 1:w
            x = ((x << 1) & mask) | (x >> (w - 1))
            x < c && (ismin = false; break)
            size += 1
            x == c && break
        end
        ismin && push!(reps, (c, size))
    end
    reps
end

"Largest eigenvalue of T_w by power iteration (used only as a scale factor)."
function scale_factor(d, w, K)
    v = ones(1 << w)
    λ = 1.0
    for _ in 1:200
        apply_T!(v, d, w, K)
        λ = norm(v)
        v ./= λ
    end
    λ
end

"""
    logZ_row(w, K, h, Mmax) -> Vector

`log Z(w, M)` for M = 1..Mmax on the torus with rows of w sites, from Tr T_w^M.
"""
function logZ_row(w, K, h, Mmax)
    d = sqrt_row_weight(w, K, h)
    λ = scale_factor(d, w, K)
    half = cld(Mmax, 2)
    tr = zeros(Mmax)
    vs = [zeros(1 << w) for _ in 0:half]
    for (c, size) in necklaces(w)
        fill!(vs[1], 0.0)
        vs[1][c + 1] = 1.0
        for k in 1:half
            copyto!(vs[k + 1], vs[k])
            apply_T!(vs[k + 1], d, w, K)
            vs[k + 1] ./= λ
        end
        for M in 1:Mmax
            a = M ÷ 2
            tr[M] += size * dot(vs[a + 1], vs[M - a + 1])
        end
    end
    [log(tr[M]) + M * log(λ) for M in 1:Mmax]
end

"Mass log(λ₀/λ₁) of T_w from the two largest eigenvalues (Krylov iteration)."
function mass_krylov(w, K, h)
    d = sqrt_row_weight(w, K, h)
    vals, _, _ = eigsolve(v -> apply_T!(copy(v), d, w, K), ones(1 << w) .+ 0.1 .* randn(1 << w),
        2, :LM; ishermitian = true, tol = 1e-13, krylovdim = 30, maxiter = 500)
    log(vals[1] / vals[2])
end

"Mass log(λ₀/λ₁) and the smallest eigenvalue of T_w from a dense spectrum (w ≤ 12)."
function mass_dense(w, K, h)
    d = sqrt_row_weight(w, K, h)
    T = zeros(1 << w, 1 << w)
    for c in 1:(1 << w)
        v = zeros(1 << w)
        v[c] = 1.0
        T[:, c] = apply_T!(v, d, w, K)
    end
    ev = eigvals(Symmetric(T))
    log(ev[end] / ev[end - 1]), ev[1]
end

# ---------------------------------------------------------------------------------------------
# Kaufman's formula, zero field
# ---------------------------------------------------------------------------------------------

"""
    logZ_kaufman(n, m, K)

`log Z` of the zero-field isotropic Ising model on the torus with rows of n sites and m rows
(Kaufman 1949): with cosh γ_l = cosh 2K coth 2K − cos(π l / n), γ_l > 0 for l ≠ 0 and
γ_0 = 2K + log tanh K (negative for K < K_c),

    Z = ½ (2 sinh 2K)^{mn/2} [ Π_odd 2cosh(mγ_l/2) + Π_odd 2sinh(mγ_l/2)
                               + Π_even 2cosh(mγ_l/2) + Π_even 2sinh(mγ_l/2) ].
"""
function logZ_kaufman(n::Integer, m::Integer, K; γs = kaufman_gammas(n, K))
    K = BigFloat(K)
    γ(l) = γs[l + 1]
    # log(2cosh x) and log|2sinh x| with the sign of sinh tracked separately
    lc(x) = abs(x) + log1p(exp(-2abs(x)))
    ls(x) = abs(x) + log(-expm1(-2abs(x)))
    terms = Tuple{BigFloat,Int}[]
    for parity in (1, 0)
        ls_sum, lc_sum, sgn = big(0.0), big(0.0), 1
        for l in parity:2:(2n - 1)
            x = m * γ(l) / 2
            lc_sum += lc(x)
            ls_sum += ls(x)
            x < 0 && (sgn = -sgn)
        end
        push!(terms, (lc_sum, 1), (ls_sum, sgn))
    end
    top = maximum(first, terms)
    s = sum(sg * exp(t - top) for (t, sg) in terms)
    top + log(s) - log(big(2.0)) + (big(m) * n / 2) * log(2sinh(2K))
end

"The 2n numbers γ_0, …, γ_{2n−1} of `logZ_kaufman` (they do not depend on m)."
function kaufman_gammas(n::Integer, K)
    K = BigFloat(K)
    c = cosh(2K) * coth(2K)
    [l == 0 ? 2K + log(tanh(K)) : acosh(c - cos(BigFloat(π) * l / n)) for l in 0:(2n - 1)]
end

"Onsager: inverse correlation length of the infinite system, zero field, K < K_c."
inverse_xi(K) = -log(tanh(K)) - 2K

# ---------------------------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------------------------

"Defects (εₛ, εₜ) of the seed (L₀, M₀) from a function logZ(L, M)."
function defects(logZ, L0, M0)
    a, b, c = logZ(L0, M0), logZ(2L0, M0), logZ(2L0, 2M0)
    -expm1(b - 2a), -expm1(c - 2b)
end

"""
Output of the rigorous recurrence for float defects; `nothing` if the seed is not admissible.
Defects are raised to `floor` first (the recurrence is order preserving, so this only weakens
the bound): Float64 traces resolve a defect only to about 1e-12, and the log-defect intervals
of `certified_gap_bound` must stay in range. Its warnings for orbits that leave the domain are
silenced; such seeds are reported as not admissible.
"""
function mass_bound(εs, εt, M0; floor = 1e-9)
    (εs < 1 && εt < 1) || return nothing
    b = with_logger(NullLogger()) do
        certified_gap_bound(max(Float64(εs), floor), max(Float64(εt), floor), M0).bound
    end
    (b === nothing || !isfinite(b)) ? nothing : b
end

"""
Best seed over L₀ ∈ `Ls`, M₀ ∈ `Ms`: the one with the largest m_cert, and separately the one
with the smallest max(εₛ, εₜ). Returns two named tuples (fields L0, M0, es, et, m); the
reported defects are after raising to `floor`.
"""
function best_seed(logZ, Ls, Ms; floor = 1e-9)
    bestm, bestd = nothing, nothing
    for L0 in Ls, M0 in Ms
        εs, εt = defects(logZ, L0, M0)
        m = mass_bound(εs, εt, M0; floor)
        rec = (L0 = L0, M0 = M0, es = max(Float64(εs), floor), et = max(Float64(εt), floor),
            m = m)
        if m !== nothing && (bestm === nothing || m > bestm.m)
            bestm = rec
        end
        if bestd === nothing || max(rec.es, rec.et) < max(bestd.es, bestd.et)
            bestd = rec
        end
    end
    bestm, bestd
end

fmt(r) = r === nothing ? "none" :
    @sprintf("(%d,%d) εₛ=%.3e εₜ=%.3e m=%s", r.L0, r.M0, r.es, r.et,
        r.m === nothing ? "—" : @sprintf("%.5f", r.m))

function main(wmax, Mmax)
    println("FLOATING-POINT DIAGNOSTIC — not certified. wmax = $wmax, Mmax = $Mmax")
    Lmax = wmax ÷ 2

    # --- validation of Kaufman's formula and of the L ↔ M symmetry ---------------------------
    println("\n== Validation (zero field): transfer-matrix trace vs Kaufman, and Z(L,M) = Z(M,L)")
    for K in (0.3, 0.6)
        tabs = Dict(w => logZ_row(w, K, 0.0, 12) for w in (2, 3, 4, 6, 8, 10))
        errK = maximum(abs(tabs[w][M] - Float64(logZ_kaufman(w, M, K)))
                       for w in keys(tabs), M in 1:12)
        errS = maximum(abs(tabs[w][M] - tabs[M][w]) for w in keys(tabs), M in keys(tabs))
        @printf("K = %.2f: max |logZ_T − logZ_Kaufman| = %.2e, ", K, errK)
        @printf("max |logZ(L,M) − logZ(M,L)| = %.2e\n", errS)
    end
    for (K, h) in ((0.3, 0.0), (0.6, 0.0), (0.6, 0.1))
        m, λmin = mass_dense(10, K, h)
        @printf("K = %.2f h = %.2f: T_10 smallest eigenvalue %.3e (> 0: positive definite), ",
            K, h, λmin)
        @printf("log(λ0/λ1) = %.6f\n", m)
    end

    # --- Table A: transfer-matrix seeds, 2 L₀ ≤ wmax ----------------------------------------
    println("\n== Table A: seeds with 2L₀ ≤ $wmax from Tr T^M (any field); ",
        "M₀ ≤ $(Mmax ÷ 2)")
    println("   L₀ even is what the Lean chain needs; odd L₀ uses positivity of the column")
    println("   transfer matrix (true here, K > 0) and is listed separately.")
    points = [(0.20, 0.0), (0.30, 0.0), (0.35, 0.0), (0.40, 0.0), (0.50, 0.0), (0.60, 0.0),
        (0.80, 0.0), (0.40, 0.1), (0.4407, 0.1), (0.50, 0.1), (0.60, 0.1), (0.80, 0.1),
        (0.4407, 0.05), (0.50, 0.05), (0.60, 0.05), (0.80, 0.05)]
    for (K, h) in points
        tabs = Dict{Int,Vector{Float64}}()
        for L0 in 1:Lmax, w in (L0, 2L0)
            haskey(tabs, w) || (tabs[w] = logZ_row(w, K, h, Mmax))
        end
        logZ(L, M) = tabs[L][M]
        Ms = 1:(Mmax ÷ 2)
        be, de = best_seed(logZ, 2:2:Lmax, Ms)
        bo, _ = best_seed(logZ, 1:2:Lmax, Ms)
        # reference mass (floating point): T_w at the two largest widths
        ws = unique([6, 8, wmax - 2, wmax])
        masses = [mass_krylov(w, K, h) for w in ws]
        exact = (h == 0 && K < KC) ? @sprintf("%.5f", inverse_xi(K)) : "n/a"
        @printf("K=%.4f h=%.2f | 1/ξ exact %s | log(λ0/λ1) of T_w: %s\n", K, h, exact,
            join((@sprintf("w=%d %.5f", w, m) for (w, m) in zip(ws, masses)), ", "))
        println("    best m_cert, even L₀: ", fmt(be))
        println("    best m_cert, odd  L₀: ", fmt(bo))
        println("    smallest max defect, even L₀: ", fmt(de))
        flush(stdout)
    end

    # --- Table B: zero field, Kaufman, large seeds -----------------------------------------
    println("\n== Table B: zero field, Kaufman formula (BigFloat), seeds of any size")
    println("   columns: K, ξ, smallest even L₀ with an admissible seed (and its best M₀),")
    println("   then the best m_cert over M₀ at L₀ ≈ 10ξ, 20ξ, 40ξ; ratio = m_cert·ξ")
    setprecision(BigFloat, 192) do
        for K in (0.20, 0.30, 0.35, 0.40, 0.42, 0.43, 0.435, 0.438, 0.44)
            ξ = 1 / inverse_xi(K)
            γcache = Dict{Int,Vector{BigFloat}}()
            cache = Dict{Tuple{Int,Int},BigFloat}()
            γs(L) = get!(() -> kaufman_gammas(L, K), γcache, L)
            logZ(L, M) = get!(() -> logZ_kaufman(L, M, K; γs = γs(L)), cache, (L, M))
            Ms = unique(round.(Int, [1:6; 8; ξ .* (1.5:0.5:14); ξ .* (16:2:24)]))
            # admissibility is scanned on a grid of even L₀: all below 16, then steps ξ/4
            Lgrid = unique(vcat(2:2:16, 2 .* round.(Int, ξ .* (1.5:0.25:12) ./ 2)))
            Lmin = nothing
            for L0 in sort(filter(>(0), Lgrid))
                b, _ = best_seed(logZ, (L0,), Ms; floor = 1e-30)
                b === nothing || (Lmin = b; break)
            end
            @printf("K=%.3f ξ=%8.3f | minimal: %s (L₀/ξ=%.1f, M₀/ξ=%.1f)\n", K, ξ,
                fmt(Lmin), Lmin.L0 / ξ, Lmin.M0 / ξ)
            for mult in (10, 20, 40)
                L0 = max(2, 2 * round(Int, mult * ξ / 2))
                b, _ = best_seed(logZ, (L0,), Ms; floor = 1e-30)
                b === nothing && continue
                @printf("      L₀≈%2dξ: %s  ratio %.3f  (M₀/ξ=%.1f)\n", mult, fmt(b),
                    b.m * ξ, b.M0 / ξ)
                empty!(cache); empty!(γcache)
            end
            flush(stdout)
        end
        # ordered phase, zero field: the criterion must fail
        println("\n== Zero field, K > K_c (Kaufman): smallest max defect, L₀ ≤ 64, M₀ ≤ 256")
        for K in (0.50, 0.60, 0.80)
            logZ(L, M) = logZ_kaufman(L, M, K)
            b, d = best_seed(logZ, 2:2:64, [1, 2, 4, 8, 16, 32, 64, 128, 256]; floor = 1e-30)
            println("K=$K: smallest max defect ", fmt(d), "; admissible seed: ", fmt(b))
        end
    end
end

wmax = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 14
Mmax = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 64
main(wmax, Mmax)
