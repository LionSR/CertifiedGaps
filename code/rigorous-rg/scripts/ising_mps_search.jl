# FLOATING-POINT DIAGNOSTIC (search), followed by an exact rational confirmation of the result.
#
# Finds a translation-invariant ring matrix-product state with small integer entries for the
# Ising chain in transverse and longitudinal fields,
#   H_L = -Σ_j Z_j Z_{j+1} - g Σ_j X_j - h Σ_j Z_j,   g = 1/4, h = 1/20,
# written as H_L = (1/20) Σ_j B_{j,j+1} with the integer two-site matrix
#   B = -20 Z⊗Z - (5 X + Z)⊗1.
#
# Stages:
#   1. (Float64) minimize the energy per site of the ring state on a short ring (BFGS with
#      finite-difference gradients);
#   2. (BigFloat) minimize the variance ⟨H²⟩ - ⟨H⟩² of the ring state at length L;
#   3. scale the tensor, round to integers, and improve the variance by an integer
#      coordinate search (BigFloat);
#   4. recompute norm, energy and variance of the integer tensor in exact rational arithmetic
#      (`Rational{BigInt}`): these numbers are exact, and are the ones the Lean file
#      `CertifiedGroundStates/IsingMPSData.lean` checks again in the kernel.
#
# The transfer blocks follow `CertifiedGroundStates/RingMPSVariance.lean`: with C_ab = Σ B[(a,b),(a',b')]
# A_a' A_b',
#   T = Σ A_a⊗A_a, F' = Σ (A_a A_b)⊗C_ab, F = Σ C_ab⊗(A_a A_b), E₂ = Σ C_ab⊗C_ab,
#   E₃ = Σ (C_ab A_c)⊗(A_a C_bc),
#   ⟨ψ|ψ⟩ = Tr T^L, ⟨ψ|H₂₀|ψ⟩ = L Tr(F' T^{L-2}),
#   ‖H₂₀ψ‖² = L [Tr(E₂ T^{L-2}) + 2 Tr(E₃ T^{L-3}) + Σ_{i=0}^{L-4} Tr(F T^i F' T^{L-4-i})],
# where H₂₀ = 20 H.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/ising_mps_search.jl D L SCALE [OUT]
using LinearAlgebra, Printf, Random, JSON3

"The integer bond matrix B = -20 Z⊗Z - (5X + Z)⊗1, index (a,b) ↦ 2a + b + 1, a, b ∈ {0, 1}."
function bond_matrix(::Type{T}) where {T}
    Z = T[1 0; 0 -1]
    X = T[0 1; 1 0]
    I2 = T[1 0; 0 1]
    -20 * kron(Z, Z) - kron(5 * X + Z, I2)
end

"The five transfer blocks (T, F', F, E₂, E₃) of the tensor A = (A₀, A₁)."
function blocks(A::Vector{Matrix{T}}) where {T}
    B = bond_matrix(T)
    idx(a, b) = 2 * a + b + 1
    C = Dict((a, b) => sum(B[idx(a, b), idx(a2, b2)] * A[a2+1] * A[b2+1]
                           for a2 in 0:1, b2 in 0:1) for a in 0:1, b in 0:1)
    P = Dict((a, b) => A[a+1] * A[b+1] for a in 0:1, b in 0:1)
    Tm = sum(kron(A[a+1], A[a+1]) for a in 0:1)
    Fp = sum(kron(P[(a, b)], C[(a, b)]) for a in 0:1, b in 0:1)
    F = sum(kron(C[(a, b)], P[(a, b)]) for a in 0:1, b in 0:1)
    E2 = sum(kron(C[(a, b)], C[(a, b)]) for a in 0:1, b in 0:1)
    E3 = sum(kron(C[(a, b)] * A[c+1], A[a+1] * C[(b, c)]) for a in 0:1, b in 0:1, c in 0:1)
    (Tm, Fp, F, E2, E3)
end

"Moments (N, E, S) of the ring state on L ≥ 4 sites for H₂₀ = Σ_j B_{j,j+1}."
function moments(A::Vector{Matrix{T}}, L::Int) where {T}
    Tm, Fp, F, E2, E3 = blocks(A)
    n = L - 4
    pows = [Matrix{T}(I, size(Tm)...)]
    for _ in 1:L
        push!(pows, pows[end] * Tm)
    end
    pw(k) = pows[k+1]
    N = tr(pw(L))
    E = L * tr(Fp * pw(L - 2))
    S = L * (tr(E2 * pw(L - 2)) + 2 * tr(E3 * pw(L - 3)) +
             sum(tr(F * pw(i) * Fp * pw(n - i)) for i in 0:n))
    (N, E, S)
end

"Energy per site and total variance of H = H₂₀ / 20."
function energy_variance(A, L)
    N, E, S = moments(A, L)
    (E / N / 20 / L, (S / N - (E / N)^2) / 400)
end

unpack(x::Vector{T}, D) where {T} = [reshape(x[1:D^2], D, D), reshape(x[D^2+1:end], D, D)]

"Central finite-difference gradient."
function fd_gradient(f, x::Vector{T}, δ) where {T}
    g = similar(x)
    for i in eachindex(x)
        xp = copy(x); xp[i] += δ
        xm = copy(x); xm[i] -= δ
        g[i] = (f(xp) - f(xm)) / (2δ)
    end
    g
end

"BFGS with backtracking line search and finite-difference gradients."
function bfgs(f, x0::Vector{T}; δ, iters, tol) where {T}
    x = copy(x0)
    n = length(x)
    Hinv = Matrix{T}(I, n, n)
    fx = f(x)
    g = fd_gradient(f, x, δ)
    for it in 1:iters
        norm(g) < tol && break
        p = -Hinv * g
        dot(p, g) >= 0 && (p = -g; Hinv = Matrix{T}(I, n, n))
        t = one(T)
        local xn, fn
        ok = false
        for _ in 1:60
            xn = x + t * p
            fn = f(xn)
            if isfinite(fn) && fn <= fx + T(1e-4) * t * dot(p, g)
                ok = true
                break
            end
            t /= 2
        end
        ok || break
        gn = fd_gradient(f, xn, δ)
        s = xn - x
        y = gn - g
        sy = dot(s, y)
        if sy > 0
            ρ = 1 / sy
            V = I - ρ * s * y'
            Hinv = V * Hinv * V' + ρ * s * s'
        end
        x, fx, g = xn, fn, gn
    end
    x, fx
end

"Integer coordinate search: change one entry by ±1 while the variance decreases."
function integer_polish(Aint::Vector{Matrix{BigInt}}, L; sweeps = 6)
    var(A) = energy_variance([BigFloat.(M) for M in A], L)[2]
    best = var(Aint)
    for sweep in 1:sweeps
        improved = false
        for a in 1:2, i in eachindex(Aint[a]), δ in (-1, 1)
            Aint[a][i] += δ
            v = var(Aint)
            if v < best
                best = v
                improved = true
            else
                Aint[a][i] -= δ
            end
        end
        improved || break
    end
    Aint, best
end

function main(args)
    D = parse(Int, args[1])
    L = parse(Int, args[2])
    scale = parse(Int, args[3])
    Random.seed!(1)
    x0 = vcat(vec(Matrix{Float64}(I, D, D) + 0.05 * randn(D, D)), vec(0.3 * randn(D, D)))
    # Stage 1: energy on a short ring.
    Lshort = 12
    fE(x) = energy_variance(unpack(x, D), Lshort)[1]
    x1, e1 = bfgs(fE, x0; δ = 1e-6, iters = 400, tol = 1e-9)
    @printf("stage 1 (Float64): energy per site on L=%d: %.12f\n", Lshort, e1)
    e, v = energy_variance(unpack(x1, D), L)
    @printf("  at L=%d: energy per site %.12f, variance %.3e\n", L, e, v)
    # Stage 2: variance at length L in BigFloat.
    setprecision(BigFloat, 192)
    fV(x) = energy_variance(unpack(x, D), L)[2]
    x2, v2 = bfgs(fV, BigFloat.(x1); δ = big"1e-25", iters = 150, tol = big"1e-22")
    e2 = energy_variance(unpack(x2, D), L)[1]
    @printf("stage 2 (BigFloat): L=%d energy per site %.12f, variance %.6e\n", L, e2, v2)
    # Stage 3: scale so that the largest entry is `scale`, round, polish.
    A2 = unpack(x2, D)
    m = maximum(abs, x2)
    Aint = [BigInt.(round.(M * scale / m)) for M in A2]
    v3 = energy_variance([BigFloat.(M) for M in Aint], L)[2]
    @printf("stage 3: rounded (largest entry %d): variance %.6e\n", scale, v3)
    Aint, v3 = integer_polish(Aint, L)
    @printf("  after integer coordinate search: variance %.6e\n", v3)
    # Stage 4: exact rational confirmation.
    N, E, S = moments(Aint, L)
    eq = (E // N) // (20 * L)
    vq = (S // N - (E // N)^2) // 400
    println("stage 4 (exact rational arithmetic):")
    println("  A0 = ", Aint[1])
    println("  A1 = ", Aint[2])
    @printf("  energy per site  = %.15f\n", Float64(eq))
    @printf("  energy           = %.12f\n", Float64(eq * L))
    @printf("  variance         = %.6e\n", Float64(vq))
    if length(args) >= 4
        open(args[4], "w") do io
            JSON3.pretty(io, Dict(
                "kind" => "exact integer moments of an integer ring MPS (certificate data)",
                "model" => "Ising ring, g = 1//4, h = 1//20; H = H20/20, B = -20ZZ - (5X+Z)⊗1",
                "D" => D, "L" => L,
                "A0" => [string.(Aint[1][i, :]) for i in 1:D],
                "A1" => [string.(Aint[2][i, :]) for i in 1:D],
                "N" => string(N), "E20" => string(E), "S20" => string(S),
                "energy_float" => Float64(eq * L), "variance_float" => Float64(vq)))
        end
    end
end

main(ARGS)
