# Review 03: brute-force sanity check (Float64 diagnostic) of CertifiedGroundStates/RingSubadditive.lean,
#   ground_mul_le:            E₀(m q) ≤ m (E₀(q) + 3),            q ≥ 2, m ≥ 1,
#   energy_density_upper_all: E₀(L) ≤ (u + 3/q) L, even L ≥ 2,    with u = E₀(q)/q,
# and of the monotonicity E₀(p)/p ≤ E₀(q)/q for even p ≤ q, on the spin-1 Heisenberg ring
# H_L = Σ_{j} S_j·S_{j+1}, bonds j → (j+1) mod L (so L = 2 has the bond twice, E₀(2) = -4).
# The ground level is computed in the sector Σ S^z = 0, which contains a ground state.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/spin1_block_bound_review03.jl
using LinearAlgebra, Printf

digit(s, j) = (s ÷ 3^j) % 3            # 0, 1, 2 ↦ S^z = -1, 0, 1

function ground(L)
    states = [s for s in 0:3^L-1 if sum(digit(s, j) - 1 for j in 0:L-1) == 0]
    idx = Dict(s => i for (i, s) in enumerate(states))
    H = zeros(length(states), length(states))
    for (i, s) in enumerate(states), j in 0:L-1
        k = (j + 1) % L
        a, b = digit(s, j), digit(s, k)
        H[i, i] += (a - 1) * (b - 1)
        # (S⁺_j S⁻_k + S⁻_j S⁺_k)/2: every allowed spin-1 matrix element is √2·√2/2 = 1
        if a < 2 && b > 0
            H[idx[s + 3^j - 3^k], i] += 1
        end
        if a > 0 && b < 2
            H[idx[s - 3^j + 3^k], i] += 1
        end
    end
    @assert H ≈ H'
    eigvals(Symmetric(H), 1:1)[1]
end

Lmax = 10
E = Dict(L => ground(L) for L in 2:Lmax)
for L in 2:Lmax
    @printf("E0(%2d) = %.9f   E0/L = %.9f\n", L, E[L], E[L] / L)
end
worst = -Inf
for q in 2:Lmax, m in 1:Lmax
    m * q <= Lmax || continue
    slack = m * (E[q] + 3) - E[m * q]
    @printf("ground_mul_le q=%d m=%d: E0(%d)=%.6f ≤ m(E0(q)+3)=%.6f  slack=%.6f %s\n", q, m,
        m * q, E[m * q], m * (E[q] + 3), slack, slack >= 0 ? "ok" : "VIOLATED")
end
bad = 0
minslack = Inf
for q in 2:Lmax, L in 2:2:Lmax
    s = (E[q] / q + 3 / q) * L - E[L]
    global minslack = min(minslack, s)
    global bad += s < 0
end
@printf("energy_density_upper_all with u = E0(q)/q, q=2..%d, even L=2..%d: violations=%d, min slack=%.6f\n",
    Lmax, Lmax, bad, minslack)
println("monotone E0/L along even L: ", all(E[L] / L <= E[L + 2] / (L + 2) for L in 2:2:Lmax-2))
# how small could the constant be on these data: max over (q, m) of (E0(mq)/m - E0(q))
c = maximum(E[m * q] / m - E[q] for q in 2:Lmax for m in 2:Lmax if m * q <= Lmax)
@printf("largest observed E0(mq)/m - E0(q) (constant needed, m ≥ 2) = %.6f (theorem: 3)\n", c)
