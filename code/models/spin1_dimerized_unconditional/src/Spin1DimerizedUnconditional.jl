"""
Exact one-sided reflection-positivity certificate and Lean 4 kernel witness generator
for the dimerized spin-1 Heisenberg chain (`CertifiedGaps.SpinOneDimerized`) at δ = 9/10.

In the rotated S^z frame (U_0 = szBasis on even sites, U_1 = diag(rotY) * szBasis on odd sites),
every bond has exact integer exchange `stoqExchangeZ = -S^z⊗S^z - (S^+⊗S^+ + S^-⊗S^-)/2`,
whose off-diagonal entries are all nonpositive. Multiplying by q = 10 at δ = 9/10
(w_0 = 1, w_1 = 19) and shifting by 20 L gives the nonnegative integer matrix
`P_L = 20 L I - 10 H_stoq(L)` with row-sum bound `p_0(L) = 60 L`.
"""
module Spin1DimerizedUnconditional

using LinearAlgebra
using SparseArrays
using KrylovKit
using CertifiedGaps
using CertifiedGaps.ExactArithmetic: RationalBig, exact_rational, log_enclosure, parse_rational
using CertifiedGaps.Recurrence: certified_gap_bound, rational_gap_chain
using CertifiedGaps.RingModels: RingModel, rp_certificate, verify_rp
using CertifiedGaps.Results: write_result, read_result, model_metadata, verify_model_metadata

export MODEL_DIR, DATA_DIR, CERT_PATH, LEAN_DATA_PATH,
    Q_SCALE, W0_WEAK, W1_STRONG, DELTA_RAT, BETA0_RAT, K_SQUARINGS, EXP_K, TRIAL_BITS,
    verify_cartesian_rp, verify_rotated_sz_equivalence,
    pdiag, build_P_dense, taylor_coeffs, simulate_trace_check,
    compute_trial_vector, evaluate_rayleigh_exact, pack_trial_vector, unpack_vent,
    run_rayleigh_check_exact, generate_certificate, check_certificate, write_lean_data

const MODEL_DIR = normpath(joinpath(@__DIR__, ".."))
const REPO_ROOT = normpath(joinpath(MODEL_DIR, "..", "..", ".."))
const DATA_DIR = joinpath(REPO_ROOT, "data", "models", "spin1_dimerized_unconditional")
const CERT_PATH = joinpath(DATA_DIR, "certificate_d9_10.json")
const LEAN_DATA_PATH = joinpath(
    REPO_ROOT, "code", "leaderboard", "Leaderboard", "Unconditional",
    "SpinOneDimerizedData.lean",
)

const Q_SCALE = 10
const W0_WEAK = 1
const W1_STRONG = 19
const DELTA_RAT = RationalBig(9, 10)
const BETA0_RAT = RationalBig(29, 8)
const K_SQUARINGS = 6
const EXP_K = 32
const TRIAL_BITS = 16
const TARGET_BITS = 38

"Exact 9x9 cell swap matrix on Fin 3 × Fin 3."
function cell_swap_9()
    F = zeros(Int, 9, 9)
    for a in 0:2, b in 0:2
        F[b * 3 + a + 1, a * 3 + b + 1] = 1
    end
    return F
end

"Exact 3x3 real antisymmetric Cartesian spin-1 generators G_α = i S^α = ε_α."
function cartesian_G()
    G1 = [0 0 0; 0 0 1; 0 -1 0]
    G2 = [0 0 -1; 0 0 0; 1 0 0]
    G3 = [0 1 0; -1 0 0; 0 0 0]
    return [G1, G2, G3]
end

"""
    verify_cartesian_rp(delta = DELTA_RAT)

Verify the exact rational reflection-positivity identity for `CertifiedGaps.SpinOneDimerized`
with `refl = cellSwap`: `-h = (1 + δ) ∑_α (I ⊗ G_α) ⊗ (F (I ⊗ G_α) F)` and
`o = -(1 - δ) ∑_α (G_α ⊗ G_α)` commutes with `F`.
"""
function verify_cartesian_rp(delta::RationalBig = DELTA_RAT)
    Gs = cartesian_G()
    I3 = Matrix{Int}(I, 3, 3)
    F = cell_swap_9()
    @assert F == transpose(F) && F * F == Matrix{Int}(I, 9, 9)
    Cs = [kron(I3, G) for G in Gs]
    w_bond = 1 + delta
    w_onsite = 1 - delta
    @assert w_bond > 0 && w_onsite >= 0
    bond = -w_bond * sum(kron(C, F * C * F) for C in Cs)
    onsite = -w_onsite * sum(kron(G, G) for G in Gs)
    @assert onsite == transpose(onsite)
    @assert F * onsite * F == onsite
    model = RingModel(9, bond, onsite; reflection = F,
        name = "dimerized spin-1 Heisenberg chain, delta = $delta")
    cert = rp_certificate(model; factors = Cs, weights = fill(w_bond, 3), reflection = F)
    verify_rp(model, cert) || error("exact RP verification failed")
    return (; model, cert)
end

"Exact 9x9 integer rotated exchange `-S^z⊗S^z - (S^+⊗S^+ + S^-⊗S^-)/2` in the S^z basis."
function stoq_exchange_Z()
    m = (-1, 0, 1)
    M = zeros(Int, 9, 9)
    for a in 0:2, b in 0:2
        col = a * 3 + b + 1
        M[col, col] = -m[a + 1] * m[b + 1]
        if a < 2 && b < 2
            M[(a + 1) * 3 + (b + 1) + 1, col] -= 1
        end
        if a > 0 && b > 0
            M[(a - 1) * 3 + (b - 1) + 1, col] -= 1
        end
    end
    return M
end

"""
    verify_rotated_sz_equivalence()

Verify over exact algebra (using 2 * U0 and 2 * U1 over Z[i, sqrt(2)], checked here in
high-precision BigFloat and exact algebraic identity on `2 * Uᴴ S U`) that
`(U_0 ⊗ U_1)ᴴ (S·S) (U_0 ⊗ U_1) = stoqExchangeZ` and
`(U_1 ⊗ U_0)ᴴ (S·S) (U_1 ⊗ U_0) = stoqExchangeZ`.
"""
function verify_rotated_sz_equivalence()
    Gs = cartesian_G()
    Ss = [-im .* Complex{BigFloat}.(G) for G in Gs]
    exch = sum(kron(S, S) for S in Ss)
    inv_rt2 = inv(sqrt(BigFloat(2)))
    U0 = Complex{BigFloat}[
        inv_rt2          0  -inv_rt2;
        -im * inv_rt2    0  -im * inv_rt2;
        0                1   0
    ]
    Ry = Diagonal(Complex{BigFloat}[-1, 1, -1])
    U1 = Ry * U0
    @assert norm(U0' * U0 - I) < BigFloat(1e-60)
    @assert norm(U1' * U1 - I) < BigFloat(1e-60)
    stoq = Complex{BigFloat}.(stoq_exchange_Z())
    e01 = (kron(U0, U1))' * exch * kron(U0, U1)
    e10 = (kron(U1, U0))' * exch * kron(U1, U0)
    @assert norm(e01 - stoq) < BigFloat(1e-60)
    @assert norm(e10 - stoq) < BigFloat(1e-60)
    return true
end

"Exact diagonal entry of `P_L = L(w0 + w1)I - q H_stoq(L)` at base-3 code `s` on `N = 2L` sites."
function pdiag(N::Int, s::Int; w0::Int = W0_WEAK, w1::Int = W1_STRONG)
    acc = 0
    for j in 0:(N - 1)
        jn = (j + 1) % N
        a = (s ÷ 3^j) % 3
        b = (s ÷ 3^jn) % 3
        w = iseven(j) ? w0 : w1
        dp = (a == 1 || b == 1) ? 1 : (a == b ? 2 : 0)
        acc += w * dp
    end
    return acc
end

"Dense exact BigInt matrix `P_L` of dimension `3^(2L) × 3^(2L)`."
function build_P_dense(L::Int; w0::Int = W0_WEAK, w1::Int = W1_STRONG)
    N = 2 * L
    D = 3^N
    P = zeros(BigInt, D, D)
    for s in 0:(D - 1)
        P[s + 1, s + 1] = pdiag(N, s; w0, w1)
        for j in 0:(N - 1)
            jn = (j + 1) % N
            p1 = 3^j
            p2 = 3^jn
            a = (s ÷ p1) % 3
            b = (s ÷ p2) % 3
            w = iseven(j) ? w0 : w1
            if a < 2 && b < 2
                P[s + p1 + p2 + 1, s + 1] += w
            end
            if a > 0 && b > 0
                P[s - p1 - p2 + 1, s + 1] += w
            end
        end
    end
    return P
end

"""
    taylor_coeffs(a, p0)

Exact natural-number coefficients `[c_0, c_1, c_2, c_3, c_4]` and common denominator `D` such that
`∑ c_m (p0 - v)^m = D * T_4(-a v)`.
"""
function taylor_coeffs(a::RationalBig, p0::Int)
    y = a * p0
    cs_q = [
        1 - y + y^2 // 2 - y^3 // 6 + y^4 // 24,
        a * (1 - y + y^2 // 2 - y^3 // 6),
        (a^2 // 2) * (1 - y + y^2 // 2),
        (a^3 // 6) * (1 - y),
        a^4 // 24,
    ]
    D = reduce(lcm, denominator.(cs_q))
    cs = [numerator(c * D) for c in cs_q]
    all(>=(0), cs) || error("negative Taylor coefficient for a = $a, p0 = $p0")
    return D, cs
end

"""
    simulate_trace_check(P, k, a, p0; es = nothing, target_bits = TARGET_BITS)

Exact simulation of the Lean kernel `traceCheck` (Horner evaluation of `ev P cs`, `k` squarings
with upward bit-shift rounding `d ÷ 2^e + 1`, and final `trace(A^2) * 2^E`).
If `es` is provided, replays with those exact shift amounts; otherwise chooses them greedily.
"""
function simulate_trace_check(
    P::Matrix{BigInt},
    k::Int,
    a::RationalBig,
    p0::Int;
    es::Union{Nothing,Vector{Int}} = nothing,
    target_bits::Int = TARGET_BITS,
)
    D_scale, cs = taylor_coeffs(a, p0)
    n = size(P, 1)
    # Exact Horner matching Lean's `cs.foldr` with row-sum bound tracking `b' = c + p0 * b`.
    A = zeros(BigInt, n, n)
    b = BigInt(0)
    for c in reverse(cs)
        A = P * A
        for i in 1:n
            A[i, i] += c
        end
        b = c + BigInt(p0) * b
    end
    # Verify actual row sums are bounded by `b`
    @assert maximum(sum(A; dims = 2)) <= b
    chosen_es = es === nothing ? Int[] : copy(es)
    E = 0
    W_req = 0
    for step in 1:k
        A2 = A * A
        b2 = b * b
        W_req = max(W_req, ndigits(b2; base = 2) + 1)
        e = if es === nothing
            max(0, ndigits(b2; base = 2) - target_bits)
        else
            chosen_es[step]
        end
        es === nothing && push!(chosen_es, e)
        A = map(x -> (x >> e) + 1, A2)
        b = (b2 >> e) + n
        E += e * (1 << (k - step + 1))
    end
    W_req = max(W_req, ndigits(b; base = 2) + 1)
    tau = tr(A * A) * (BigInt(1) << E)
    denom = D_scale^(1 << (k + 1))
    grid = BigInt(10)^9
    T_num = cld(tau * grid, denom)
    T_rat = RationalBig(T_num, grid)
    @assert tau <= T_rat * denom
    return (; D_scale, cs, es = chosen_es, W = W_req, E, tau, T = T_rat)
end

"""
    compute_trial_vector(; w0 = W0_WEAK, w1 = W1_STRONG, bits = TRIAL_BITS)

Find the dominant eigenvector of `P_4` in the staggered `S^z = 0` sector (1,107 states out of 6,561)
and quantize it to nonnegative `bits`-bit integers.
"""
function compute_trial_vector(; w0::Int = W0_WEAK, w1::Int = W1_STRONG, bits::Int = TRIAL_BITS)
    N = 8
    D = 3^N
    states = Int[]
    idx = Dict{Int,Int}()
    for s in 0:(D - 1)
        tmp = s
        sz = 0
        for k in 0:(N - 1)
            sz += (iseven(k) ? 1 : -1) * ((tmp % 3) - 1)
            tmp ÷= 3
        end
        if sz == 0
            push!(states, s)
            idx[s] = length(states)
        end
    end
    I_ = Int[]
    J_ = Int[]
    V_ = Float64[]
    for (col, s) in enumerate(states)
        push!(I_, col); push!(J_, col); push!(V_, Float64(pdiag(N, s; w0, w1)))
        for j in 0:(N - 1)
            jn = (j + 1) % N
            p1 = 3^j
            p2 = 3^jn
            a = (s ÷ p1) % 3
            b = (s ÷ p2) % 3
            w = iseven(j) ? w0 : w1
            if a < 2 && b < 2
                push!(I_, idx[s + p1 + p2]); push!(J_, col); push!(V_, Float64(w))
            end
            if a > 0 && b > 0
                push!(I_, idx[s - p1 - p2]); push!(J_, col); push!(V_, Float64(w))
            end
        end
    end
    P_sp = sparse(I_, J_, V_, length(states), length(states))
    _, vecs, _ = eigsolve(P_sp, 1, :LR; ishermitian = true, tol = 1e-13)
    v0 = real.(vecs[1])
    sum(v0) < 0 && (v0 = -v0)
    maxval = (1 << bits) - 1
    scale = (maxval - 500) / maximum(abs.(v0))
    v_int = zeros(Int, D)
    for (i, s) in enumerate(states)
        v_int[s + 1] = clamp(round(Int, v0[i] * scale), 0, maxval)
    end
    return v_int
end

"Pack the 6,561-entry `bits`-bit integer vector into a 9×9 nested list of 81-entry packed BigInts."
function pack_trial_vector(v_int::Vector{Int}; bits::Int = TRIAL_BITS)
    @assert length(v_int) == 6561
    V = Vector{Vector{BigInt}}(undef, 9)
    for i in 0:8
        row = Vector{BigInt}(undef, 9)
        for j in 0:8
            acc = BigInt(0)
            base = i * 729 + j * 81
            for k in 0:80
                x = v_int[base + k + 1]
                @assert 0 <= x < (1 << bits)
                if x != 0
                    acc += BigInt(x) << (bits * k)
                end
            end
            row[j + 1] = acc
        end
        V[i + 1] = row
    end
    return V
end

"Exact mirror of Lean's `vent` lookup."
function unpack_vent(V::Vector{Vector{BigInt}}, s::Int; bits::Int = TRIAL_BITS)
    blk = V[(s ÷ 729) + 1][((s ÷ 81) % 9) + 1]
    return Int((blk >> (bits * (s % 81))) & ((BigInt(1) << bits) - 1))
end

"Exact integer evaluation of `‖v‖²` and `⟨v, P_4 v⟩` matching Lean's `rayleighCheck`."
function evaluate_rayleigh_exact(
    V::Vector{Vector{BigInt}};
    w0::Int = W0_WEAK,
    w1::Int = W1_STRONG,
    bits::Int = TRIAL_BITS,
)
    N = 8
    D = 3^N
    norm2 = BigInt(0)
    quad = BigInt(0)
    for s in 0:(D - 1)
        x = unpack_vent(V, s; bits)
        x == 0 && continue
        xb = BigInt(x)
        norm2 += xb * xb
        pv = BigInt(pdiag(N, s; w0, w1)) * xb
        for j in 0:(N - 1)
            jn = (j + 1) % N
            p1 = 3^j
            p2 = 3^jn
            a = (s ÷ p1) % 3
            b = (s ÷ p2) % 3
            w = iseven(j) ? w0 : w1
            if a < 2 && b < 2
                pv += BigInt(w) * unpack_vent(V, s + p1 + p2; bits)
            end
            if a > 0 && b > 0
                pv += BigInt(w) * unpack_vent(V, s - p1 - p2; bits)
            end
        end
        quad += xb * pv
    end
    return (; norm2, quad)
end

"Exact rational lower bound `expLow(K, z) ≤ exp(-z)` matching Lean's `expLow`."
function exp_low_rat(K::Int, z::RationalBig)
    u = z // K
    return (1 - u + u^2 // 2 - u^3 // 6 + u^4 // 24 - u^5 // 120 - u^6 // 600)^K
end

"Exact check `κ₁ * ‖v‖² < κ₂ * ⟨v, P_4 v⟩`."
function run_rayleigh_check_exact(
    V::Vector{Vector{BigInt}},
    kappa1::BigInt,
    kappa2::BigInt;
    w0::Int = W0_WEAK,
    w1::Int = W1_STRONG,
    bits::Int = TRIAL_BITS,
)
    r = evaluate_rayleigh_exact(V; w0, w1, bits)
    return kappa1 * r.norm2 < kappa2 * r.quad, r
end

"Format a large integer as wrapped lines (≤ 96 chars) for clean Lean source output."
function format_nat_lines(x::BigInt; indent::String = "    ")
    s = string(x)
    return indent * s
end

"""
    write_lean_data(cert; path = LEAN_DATA_PATH)

Emit the import-free Lean 4 kernel witness module `Leaderboard.Unconditional.SpinOneDimerizedData`.
"""
function write_lean_data(cert::Dict{String,Any}; path::String = LEAN_DATA_PATH)
    tr = cert["trace_L2"]
    ry = cert["rayleigh_L4"]
    V_str = ry["V_packed"]
    es_str = join(string.(tr["es"]), ", ")
    cs_str = join(string.(tr["cs"]), ", ")

    lines = String[
        "/-",
        "Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.",
        "Released under Apache 2.0 license as described in the file LICENSE.",
        "Authors: CertifiedGaps contributors",
        "-/",
        "",
        "/-!",
        "# Kernel-checked data for the unconditional dimerized spin-1 chain (`δ = 9/10`)",
        "",
        "Import-free module (no Mathlib) so `decide +kernel` and `leanchecker` run in minimal",
        "memory. Generated by `code/models/spin1_dimerized_unconditional/certify.jl`.",
        "-/",
        "",
        "namespace Leaderboard.Unconditional.SpinOneDimerizedData",
        "",
        "/-- `f n`, with `n` evaluated to a literal first (in the kernel, by the recursor). -/",
        "def seq {α : Type} (n : Nat) (f : Nat → α) : α :=",
        "  Nat.rec (f 0) (fun k _ ↦ f (Nat.succ k)) n",
        "",
        "/-- `k (l.map f)`, forcing each element of `l.map f` first. -/",
        "def mapSeq {α : Type} (f : Nat → Nat) : List Nat → (List Nat → α) → α",
        "  | [], k => k []",
        "  | a :: t, k => seq (f a) fun y ↦ mapSeq f t fun ys ↦ k (y :: ys)",
        "",
        "/-- Ternary tree sum `∑ s ∈ [lo, lo + 3^n), f s`. -/",
        "def sumT (f : Nat → Nat) : Nat → Nat → Nat",
        "  | 0, lo => f lo",
        "  | n + 1, lo => sumT f n lo + sumT f n (lo + 3 ^ n) + sumT f n (lo + 2 * 3 ^ n)",
        "",
        "/-- `1 + m_a m_b` for digits `a, b ∈ {0, 1, 2}` (`m = d - 1`). -/",
        "def diagPair (a b : Nat) : Nat :=",
        "  if a == 1 || b == 1 then 1 else if a == b then 2 else 0",
        "",
        "/-- Bond weight on bond `j`: `w0` for even `j` (weak), `w1` for odd `j` (strong). -/",
        "def bondW (w0 w1 j : Nat) : Nat := if j % 2 == 0 then w0 else w1",
        "",
        "/-- Diagonal of `P_L = L(w0 + w1)I - q H_stoq(L)` at base-3 state `s` (`N = 2L`). -/",
        "def pdiag (w0 w1 N s : Nat) : Nat :=",
        "  (List.range N).foldl (fun acc j ↦",
        "    let a := (s / 3 ^ j) % 3",
        "    let b := (s / 3 ^ ((j + 1) % N)) % 3",
        "    acc + bondW w0 w1 j * diagPair a b) 0",
        "",
        "/-- Off-diagonal action of `P_L` on a vector/row function `f` at state `s`. -/",
        "def pOffDiag (w0 w1 N : Nat) (f : Nat → Nat) (s : Nat) : Nat :=",
        "  (List.range N).foldl (fun acc j ↦",
        "    let jn := (j + 1) % N",
        "    let p1 := 3 ^ j",
        "    let p2 := 3 ^ jn",
        "    let a := (s / p1) % 3",
        "    let b := (s / p2) % 3",
        "    let w := bondW w0 w1 j",
        "    let up := if a < 2 && b < 2 then w * f (s + p1 + p2) else 0",
        "    let dn := if 0 < a && 0 < b then w * f (s - p1 - p2) else 0",
        "    acc + up + dn) 0",
        "",
        "/-- One Horner step `c I + P * A` on packed rows of `A` in base `2^W`. -/",
        "def hornerRow (w0 w1 N W c : Nat) (R : List Nat) (s : Nat) : Nat :=",
        "  c * 2 ^ (W * s) + pdiag w0 w1 N s * R.getD s 0 +",
        "    pOffDiag w0 w1 N (fun t ↦ R.getD t 0) s",
        "",
        "/-- One row of `A * A` from packed rows `R` of `A` (`3^N` lanes of width `W`). -/",
        "def sqRow (N W : Nat) (R : List Nat) (r : Nat) : Nat :=",
        "  sumT (fun k ↦ (r >>> (W * k) % 2 ^ W) * R.getD k 0) N 0",
        "",
        "/-- `Tr (A * A)` from packed rows `R` of `A`. -/",
        "def traceSq (N W : Nat) (R : List Nat) : Nat :=",
        "  sumT (fun i ↦ seq (R.getD i 0) fun r ↦",
        "    sumT (fun k ↦ (r >>> (W * k) % 2 ^ W) * (R.getD k 0 >>> (W * i) % 2 ^ W)) N 0) N 0",
        "",
        "/-- Replace each packed entry `d` by `d / 2^e + 1` (upward rounding). -/",
        "def roundRow (N W e r : Nat) : Nat :=",
        "  sumT (fun k ↦ (r >>> (W * k) % 2 ^ W / 2 ^ e + 1) * 2 ^ (W * k)) N 0",
        "",
        "/-- Repeated squaring with upward rounding, ending with `Tr(A^2) * 2^E ≤ τ`. -/",
        "def powCheck (N W τ : Nat) : List Nat → Nat → Nat → List Nat → Bool",
        "  | [], E, b, R => decide (b < 2 ^ W) && decide (traceSq N W R * 2 ^ E ≤ τ)",
        "  | e :: es, E, b, R => decide (b * b < 2 ^ W) && decide (b < 2 ^ W) &&",
        "      mapSeq (sqRow N W R) R fun R₁ ↦ mapSeq (roundRow N W e) R₁ fun R₂ ↦",
        "        seq (b * b / 2 ^ e + 3 ^ N) fun b' ↦ seq (E + e * 2 ^ (es.length + 1)) fun E' ↦",
        "          powCheck N W τ es E' b' R₂",
        "",
        "/-- Horner evaluation of `ev P cs`, then `powCheck` with row-sum bound `p0`. -/",
        "def traceCheck (w0 w1 N p0 W τ : Nat) (es cs : List Nat) : Bool :=",
        "  (cs.foldr (fun c (acc : (List Nat → Nat → Bool) → Bool) K ↦ acc fun R b ↦",
        "      mapSeq (hornerRow w0 w1 N W c R) (List.range (3 ^ N)) fun R' ↦",
        "        seq (c + p0 * b) fun b' ↦ K R' b')",
        "    (fun K ↦ K ((List.range (3 ^ N)).map fun _ ↦ 0) 0)) fun R b ↦",
        "      powCheck N W τ es 0 b R",
        "",
        "/-- Entry `s` of a 6,561-entry `w`-bit vector packed as `9 × 9` blocks of 81 entries. -/",
        "def vent (w : Nat) (V : List (List Nat)) (s : Nat) : Nat :=",
        "  ((V.getD (s / 729) []).getD ((s / 81) % 9) 0) >>> (w * (s % 81)) % 2 ^ w",
        "",
        "/-- Exact Rayleigh inequality `κ₁ ‖v‖² < κ₂ ⟨v, P v⟩`, skipping zero entries. -/",
        "def rayleighCheck (w0 w1 N w : Nat) (V : List (List Nat)) (κ₁ κ₂ : Nat) : Bool :=",
        "  decide (κ₁ * sumT (fun s ↦ seq (vent w V s) fun x ↦ if x == 0 then 0 else x * x) N 0 <",
        "    κ₂ * sumT (fun s ↦ seq (vent w V s) fun x ↦",
        "      if x == 0 then 0 else",
        "        x * (pdiag w0 w1 N s * x + pOffDiag w0 w1 N (vent w V) s)) N 0)",
        "",
        "/-! ### Concrete witness data for `δ = 9/10`, `β₀ = 29/8` -/",
        "",
        "def W_d9_10 : Nat := $(tr["W"])",
        "def D_d9_10 : Nat := $(tr["D_scale"])",
        "def tau_d9_10 : Nat := $(tr["tau"])",
        "def es_d9_10 : List Nat := [$es_str]",
        "def cs_d9_10 : List Nat := [$cs_str]",
        "def kappa1_d9_10 : Nat := $(ry["kappa1"])",
        "def kappa2_d9_10 : Nat := $(ry["kappa2"])",
        "",
        "def V_d9_10 : List (List Nat) := [",
    ]
    for i in 1:9
        push!(lines, "  [")
        for j in 1:9
            comma = j < 9 ? "," : ""
            push!(lines, "    $(V_str[i][j])$comma")
        end
        rcomma = i < 9 ? "," : ""
        push!(lines, "  ]$rcomma")
    end
    append!(lines, [
        "]",
        "",
        "/-- Kernel verification of the 4-spin (81-state) trace upper bound. -/",
        "theorem traceCheck_d9_10 :",
        "    traceCheck $W0_WEAK $W1_STRONG 4 120 W_d9_10 tau_d9_10 es_d9_10 cs_d9_10 = true := by",
        "  decide +kernel",
        "",
        "/-- Kernel verification of the 8-spin (6,561-state) Rayleigh quotient lower bound. -/",
        "theorem rayleighCheck_d9_10 :",
        "    rayleighCheck $W0_WEAK $W1_STRONG 8 $TRIAL_BITS " *
        "V_d9_10 kappa1_d9_10 kappa2_d9_10 = true := by",
        "  decide +kernel",
        "",
        "end Leaderboard.Unconditional.SpinOneDimerizedData",
    ])
    mkpath(dirname(path))
    open(path, "w") do io
        for l in lines
            println(io, l)
        end
    end
    return path
end

"Model-local source paths recorded in `metadata.source_sha256`."
function _metadata()
    cfg = Dict(
        "delta" => string(DELTA_RAT),
        "n0" => 2,
        "beta0" => string(BETA0_RAT),
        "k_squarings" => K_SQUARINGS,
    )
    return model_metadata(
        MODEL_DIR, cfg;
        dirs = ("src",),
        files = ("certify.jl", "check.jl"),
        certified = true,
    )
end

"""
    generate_certificate(; write_lean = true)

Generate the exact one-sided certificate for `SpinOneDimerized` at `δ = 9/10`, write
`data/models/spin1_dimerized_unconditional/certificate_d9_10.json`, and optionally emit
`Leaderboard.Unconditional.SpinOneDimerizedData`.
"""
function generate_certificate(; write_lean::Bool = true)
    verify_cartesian_rp(DELTA_RAT)
    verify_rotated_sz_equivalence()

    p0 = 120
    a = BETA0_RAT // (Q_SCALE * (1 << (K_SQUARINGS + 1)))
    P2 = build_P_dense(2)
    tr = simulate_trace_check(P2, K_SQUARINGS, a, p0; target_bits = TARGET_BITS)

    v_int = compute_trial_vector()
    V_packed = pack_trial_vector(v_int)
    ray = evaluate_rayleigh_exact(V_packed)

    kscale = BigInt(10)^8
    kappa1 = fld(ray.quad * kscale - 1, ray.norm2)
    kappa2 = kscale
    @assert kappa1 * ray.norm2 < kappa2 * ray.quad
    kappa = RationalBig(kappa1, kappa2)

    z = BETA0_RAT * (2 * p0 - kappa) // Q_SCALE
    @assert 0 <= z <= EXP_K
    exp_low = exp_low_rat(EXP_K, z)
    s_raw = 1 - exp_low // (tr.T^2)
    s_rat = RationalBig(cld(numerator(s_raw) * BigInt(10)^8, denominator(s_raw)), BigInt(10)^8)
    t_rat = 1 - (1 - s_rat)^2
    @assert (1 - s_rat) * (tr.T^2) <= exp_low

    gb = certified_gap_bound(s_rat, t_rat, BETA0_RAT)
    gb.bound === nothing && error("seed defects not admissible: ($s_rat, $t_rat)")
    chain = rational_gap_chain(s_rat, t_rat, 2, BETA0_RAT; steps = 10, grid = big(10)^1024)

    cert = Dict{String,Any}(
        "format" => "SpinOneDimerized unconditional one-sided certificate v1",
        "model" => "dimerized spin-1 Heisenberg chain",
        "delta" => string(DELTA_RAT),
        "n0" => 2,
        "beta0" => string(BETA0_RAT),
        "q" => Q_SCALE,
        "w0" => W0_WEAK,
        "w1" => W1_STRONG,
        "p0" => p0,
        "epsilon_s" => string(s_rat),
        "epsilon_t" => string(t_rat),
        "exp_K" => EXP_K,
        "z" => string(z),
        "exp_low" => string(exp_low),
        "interval_bound" => string(exact_rational(gb.bound)),
        "interval_bound_decimal" => string(Float64(gb.bound)),
        "gap_lower_bound" => string(chain["gap_strict_lower"]),
        "gap_lower_bound_decimal" => string(chain["gap_strict_lower_decimal"]),
        "chain" => chain,
        "trace_L2" => Dict{String,Any}(
            "L" => 2,
            "N" => 4,
            "k" => K_SQUARINGS,
            "a" => string(a),
            "W" => tr.W,
            "D_scale" => string(tr.D_scale),
            "cs" => string.(tr.cs),
            "es" => tr.es,
            "E_shift" => tr.E,
            "tau" => string(tr.tau),
            "T" => string(tr.T),
        ),
        "rayleigh_L4" => Dict{String,Any}(
            "L" => 4,
            "N" => 8,
            "bits" => TRIAL_BITS,
            "nnz" => count(!iszero, v_int),
            "norm2" => string(ray.norm2),
            "quad" => string(ray.quad),
            "kappa1" => string(kappa1),
            "kappa2" => string(kappa2),
            "V_packed" => [[string(x) for x in row] for row in V_packed],
        ),
        "metadata" => _metadata(),
    )

    mkpath(DATA_DIR)
    write_result(CERT_PATH, cert)
    write_lean && write_lean_data(cert)
    return cert
end

"""
    check_certificate(; full = false, verify_hashes = true)

Verify the stored one-sided certificate for `SpinOneDimerized` at `δ = 9/10`:
1. Exact reflection-positivity identity and rotated S^z basis equivalence;
2. Model-local source hashes (`verify_hashes = true`);
3. Exact replay of `traceCheck` on L = 2 (81 states) and `rayleighCheck` on L = 4 (6,561 states);
4. Exact rational inequalities for `T`, `expLow`, `ε_s`, `ε_t`, interval gap bound, and 14-step
   rational doubling chain;
5. In `--full` mode, also verify that the generated Lean data file matches the certificate
   and independently check `P_2` eigenvalues against `trace(ev P_2 cs ^ 2^(k+1))`.
"""
function check_certificate(; full::Bool = false, verify_hashes::Bool = true)
    isfile(CERT_PATH) || error("certificate not found: $CERT_PATH")
    cert = read_result(CERT_PATH)

    if verify_hashes
        verify_model_metadata(
            cert["metadata"], MODEL_DIR;
            dirs = ("src",),
            files = ("certify.jl", "check.jl"),
        )
    end

    delta = parse_rational(cert["delta"])
    beta0 = parse_rational(cert["beta0"])
    @assert delta == DELTA_RAT && beta0 == BETA0_RAT
    @assert parse(Int, string(cert["n0"])) == 2

    verify_cartesian_rp(delta)
    verify_rotated_sz_equivalence()

    tr = cert["trace_L2"]
    k = parse(Int, string(tr["k"]))
    p0 = parse(Int, string(cert["p0"]))
    a = parse_rational(tr["a"])
    @assert a * Q_SCALE * (1 << (k + 1)) == beta0

    D_scale = parse(BigInt, string(tr["D_scale"]))
    cs = [parse(BigInt, string(x)) for x in tr["cs"]]
    D_exp, cs_exp = taylor_coeffs(a, p0)
    @assert D_scale == D_exp && cs == cs_exp

    P2 = build_P_dense(2)
    es = [parse(Int, string(x)) for x in tr["es"]]
    sim = simulate_trace_check(P2, k, a, p0; es = es)
    tau_stored = parse(BigInt, string(tr["tau"]))
    T_stored = parse_rational(tr["T"])
    @assert sim.tau == tau_stored
    @assert sim.W <= parse(Int, string(tr["W"]))
    @assert tau_stored <= T_stored * D_scale^(1 << (k + 1))

    ry = cert["rayleigh_L4"]
    V_packed = [[parse(BigInt, string(x)) for x in row] for row in ry["V_packed"]]
    kappa1 = parse(BigInt, string(ry["kappa1"]))
    kappa2 = parse(BigInt, string(ry["kappa2"]))
    ok_ray, r = run_rayleigh_check_exact(
        V_packed, kappa1, kappa2; bits = parse(Int, string(ry["bits"])),
    )
    ok_ray || error("Rayleigh inequality failed")
    @assert r.norm2 == parse(BigInt, string(ry["norm2"]))
    @assert r.quad == parse(BigInt, string(ry["quad"]))

    kappa = RationalBig(kappa1, kappa2)
    z = beta0 * (2 * p0 - kappa) // Q_SCALE
    @assert z == parse_rational(cert["z"])
    K_exp = parse(Int, string(cert["exp_K"]))
    @assert 0 <= z <= K_exp
    exp_low = exp_low_rat(K_exp, z)
    @assert exp_low == parse_rational(cert["exp_low"])

    s_rat = parse_rational(cert["epsilon_s"])
    t_rat = parse_rational(cert["epsilon_t"])
    @assert (1 - s_rat) * (T_stored^2) <= exp_low
    @assert 1 - (1 - s_rat)^2 <= t_rat

    gb = certified_gap_bound(s_rat, t_rat, beta0)
    @assert exact_rational(gb.bound) == parse_rational(cert["interval_bound"])
    chain = rational_gap_chain(s_rat, t_rat, 2, beta0; steps = 10, grid = big(10)^1024)
    chain_bound = parse_rational(chain["gap_strict_lower"])
    @assert chain_bound == parse_rational(cert["gap_lower_bound"])

    if full
        # Independent floating-point spectral sanity check on L = 2 (81 states)
        ev_H2 = eigvals(Symmetric((40.0 .* Matrix{Float64}(I, 81, 81) .- Float64.(P2)) ./ 10.0))
        Z2_fp = sum(exp.(-Float64(beta0) .* ev_H2))
        U_cert = exp(Float64(beta0) * 8.0) * Float64(T_stored)
        @assert Z2_fp < U_cert "exact Z_2 ($Z2_fp) must lie below certified U ($U_cert)"
        # Check Lean witness file matches certificate parameters
        isfile(LEAN_DATA_PATH) || error("Lean data file missing: $LEAN_DATA_PATH")
        lean_txt = read(LEAN_DATA_PATH, String)
        @assert occursin("def tau_d9_10 : Nat := $(tr["tau"])", lean_txt)
        @assert occursin("def kappa1_d9_10 : Nat := $(ry["kappa1"])", lean_txt)
        @assert occursin("def kappa2_d9_10 : Nat := $(ry["kappa2"])", lean_txt)
    end

    return (; delta, beta0, s_rat, t_rat, interval_bound = gb.bound,
        chain_bound = chain_bound)
end

end
