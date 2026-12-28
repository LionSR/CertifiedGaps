# Review 03 (independent of ising_ground_state_lean.jl; shares no code with it).
# Floating-point and exact-integer sanity checks of CertifiedGroundStates/IsingGroundState.lean for
# H_L = -Σ Z_j Z_{j+1} - (1/4) Σ X_j - (1/20) Σ Z_j on a ring. Diagnostics, not certificates
# (parts A, B are Float64; parts C, D are exact integer arithmetic).
#
# A. dense diagonalization at L = 4..12: E₀(L), E₀(L)/L, gap;
# B. the ring MPS vector from the 8 integers at L = 6..12: energy, variance, weight outside the
#    exact ground state;
# C. the Collatz–Wielandt inequality of `cw6`, recomputed on integers from the Lean source;
# D. moments of the MPS at L = 64, 1024 by a correlator sum Σ_k ⟨h_0 h_k⟩ over site transfer
#    matrices (BigInt), not the geometric-sum formula used in Lean.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/ising_ring_review03.jl
using LinearAlgebra, Printf

const LEAN = joinpath(@__DIR__, "..", "..", "..", "lean", "CertifiedGroundStates", "IsingGroundState.lean")
const A0 = [62865 65669; 94331 100000]      # tensorZ 0: spin up, Z = +1
const A1 = [-31942 26837; -75164 60345]     # tensorZ 1: spin down

zval(s, j) = 1 - 2 * ((s >> j) & 1)         # bit j of s is the spin at site j; 0 ↦ Z = +1

"Dense H_L in the Z basis, from the definition (bond j → j+1 mod L, one on-site term per site)."
function hamiltonian(L)
    n = 1 << L
    H = zeros(n, n)
    for s in 0:n-1
        d = 0.0
        for j in 0:L-1
            d += -zval(s, j) * zval(s, (j + 1) % L) - zval(s, j) / 20
            H[(s ⊻ (1 << j)) + 1, s + 1] += -1 / 4
        end
        H[s + 1, s + 1] += d
    end
    H
end

"ψ(s) = Tr(A_{s_0} ⋯ A_{s_{L-1}}) with Float64 matrices scaled by 1e-5."
function mps(L)
    B = (A0 ./ 1e5, A1 ./ 1e5)
    [tr(prod(B[((s >> j) & 1) + 1] for j in 0:L-1)) for s in 0:(1 << L)-1]
end

println("A/B. exact diagonalization and the MPS vector")
E0 = Dict{Int,Float64}()
for L in 4:2:12
    F = eigen(Symmetric(hamiltonian(L)))
    E0[L] = F.values[1]
    @printf("L=%2d  E0=%.12f  E0/L=%.12f  gap=%.9f", L, F.values[1], F.values[1] / L,
        F.values[2] - F.values[1])
    if L >= 6
        H = hamiltonian(L)
        ψ = mps(L); ψ ./= norm(ψ)
        e = dot(ψ, H * ψ)
        v = norm(H * ψ)^2 - e^2
        φ = F.vectors[:, 1]
        r = ψ - φ * dot(φ, ψ)
        @printf("  | MPS: <H>=%.12f  <H>-E0=%.3e  var=%.3e  weight_out=%.3e  var/gap^2=%.3e",
            e, e - F.values[1], v, dot(r, r), v / (F.values[2] - F.values[1])^2)
    end
    println()
end
println("monotone E0/L along even L: ",
    all(E0[L] / L <= E0[L + 2] / (L + 2) + 1e-13 for L in 4:2:10))
@printf("E0(6) - (-6.391774806848) = %.3e (must be ≥ 0)\n", E0[6] + 6.391774806848)
@printf("E0(12)/12 = %.12f; theorem window for E0(64)/64: [%.12f, %.12f]\n", E0[12] / 12,
    -68.178931564 / 64, -68.178931213 / 64)

println("\nC. cw6 on integers")
src = read(LEAN, String)
m = match(r"def cwVector6 : List ℤ := \[(.*?)\]"s, src)
v = parse.(BigInt, split(replace(m.captures[1], r"\s" => ""), ","))
@assert length(v) == 64
lam, den = big(-127835496136960), big(1000000000000)
ok = true
slack = BigFloat(Inf)
for s in 0:63
    d = sum(-20 * zval(s, j) * zval(s, (j + 1) % 6) - zval(s, j) for j in 0:5)
    Hv = d * v[s + 1] - 5 * sum(v[(s ⊻ (1 << j)) + 1] for j in 0:5)   # 20 (H v)(s)
    global ok &= v[s + 1] > 0 && lam * v[s + 1] <= den * Hv
    global slack = min(slack, BigFloat(den * Hv - lam * v[s + 1]) / BigFloat(den * 20 * v[s + 1]))
end
@printf("cwCheck = %s; lam/(20 den) = %.12f; min_s (Hv/v)(s) - a = %.3e\n", ok,
    Float64(lam // (20 * den)), Float64(slack))

println("\nD. moments at L = 64, 1024 from Σ_k <h_0 h_k> (exact integers, 20 h)")
# 20 h = -20 Z⊗Z - 5 X⊗1 - Z⊗1 as a sum of product operators (c, P, Q)
const Zm = BigInt[1 0; 0 -1]; const Xm = BigInt[0 1; 1 0]; const Im = BigInt[1 0; 0 1]
const TERMS = [(-20, Zm, Zm), (-5, Xm, Im), (-1, Zm, Im)]
const AB = (BigInt.(A0), BigInt.(A1))
"Site transfer matrix Σ O[a,a'] A_a ⊗ A_a'."
site(O) = sum(O[a, b] * kron(AB[a], AB[b]) for a in 1:2, b in 1:2)
function moments(L)
    T = site(Im)
    pw = Vector{Matrix{BigInt}}(undef, L + 1)
    pw[1] = Matrix{BigInt}(I, 4, 4)
    for i in 1:L
        pw[i + 1] = pw[i] * T
    end
    P(i) = pw[i + 1]
    N = tr(P(L))
    E = L * sum(c * tr(site(p) * site(q) * P(L - 2)) for (c, p, q) in TERMS)
    S = big(0)
    for (c, p, q) in TERMS, (c2, p2, q2) in TERMS
        cc = c * c2
        S += cc * tr(site(p * p2) * site(q * q2) * P(L - 2))                    # k = 0
        S += cc * tr(site(p) * site(q * p2) * site(q2) * P(L - 3))              # k = 1
        S += cc * tr(site(p * q2) * site(q) * P(L - 3) * site(p2))              # k = L - 1
        for k in 2:L-2
            S += cc * tr(site(p) * site(q) * P(k - 2) * site(p2) * site(q2) * P(L - k - 2))
        end
    end
    N, E, L * S
end
for (L, elo, ehi, dE, Vn, dV) in ((64, -68178931214, -68178931213, 10^9, 1371, 10^10),
        (1024, -1090862899414, -1090862899413, 10^9, 2194, 10^9))
    N, E, S = moments(L)
    chk = N > 0 && elo * (20 * N) <= E * dE && E * dE <= ehi * (20 * N) &&
          (S * N - E * E) * dV <= Vn * (400 * (N * N))
    setprecision(BigFloat, 400) do
        e = BigFloat(E) / (20 * BigFloat(N))
        var = (BigFloat(S) * N - BigFloat(E)^2) / (400 * BigFloat(N)^2)
        @printf("L=%d  <H>=%.12f  var=%.6e  trialCheck inequalities hold: %s\n", L,
            Float64(e), Float64(var), chk)
    end
end
