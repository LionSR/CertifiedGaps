# CERTIFICATE GENERATOR (exact integer and rational arithmetic; the only floating-point step is
# the starting vector of the Collatz–Wielandt bound, whose inequality is then checked exactly).
#
# Writes `code/lean/CertifiedGroundStates/IsingGroundState.lean`: the data and the instances of
# the ground-state certificate for the Ising ring
#   H_L = -Σ_j Z_j Z_{j+1} - (1/4) Σ_j X_j - (1/20) Σ_j Z_j
# with the integer ring matrix-product state found by `ising_mps_search.jl`. Every number in
# the Lean file is rechecked by the Lean kernel (`decide +kernel`) or by `norm_num`; this
# script only chooses them. It computes, in exact arithmetic,
#
#   1. a Collatz–Wielandt lower bound on the ring of p = 6 sites: a positive integer vector v
#      (BigFloat power iteration, rounded) and the largest decimal a with a v ≤ H v entrywise;
#   2. for each length L the integer moments N = ⟨ψ|ψ⟩, E = ⟨ψ|20H|ψ⟩, S = ‖20Hψ‖² of the ring
#      state by binary powering of the pair (T^a, Σ_{i+j=a-1} T^i F' T^j), as in
#      `CertifiedGroundStates/ListMatrix.lean`, and from them decimal bounds e_lo ≤ ⟨H⟩ ≤ e_hi, σ² ≤ V;
#   3. the certificate arithmetic with the gap Δ > 0.392: t ≥ e_hi - (L/p) a,
#      lower ≤ e_lo - V/(Δ - t), w ≥ V/(Δ(Δ - t)).
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/ising_ground_state_lean.jl \
#          MPS.json OUT.lean OUT.json L [L ...]
using LinearAlgebra, Printf, JSON3

const GAP = 392 // 1000   # Δ > 0.392, `CertifiedGroundStates.Ising.gapGT`

# ---------------------------------------------------------------- Collatz–Wielandt, p sites

"`20 E(s)`: the integer classical energy of the configuration `s` (bit j = spin at site j)."
function diagonal20(p::Int, s::Int)
    z(j) = 1 - 2 * ((s >> j) & 1)
    sum(-20 * z(j) * z((j + 1) % p) - z(j) for j in 0:p-1)
end

"`20 (H x)(s)` for an integer vector `x` indexed by `s + 1`."
apply20(p, x, s) = diagonal20(p, s) * x[s+1] - 5 * sum(x[(s⊻(1<<j))+1] for j in 0:p-1)

"Positive integer vector close to the ground state of the ring of `p` sites."
function cw_vector(p::Int; digits = 18, iters = 4000)
    n = 2^p
    setprecision(BigFloat, 256) do
        shift = big(2p)   # 20(shift) exceeds every eigenvalue of 20H in modulus
        x = ones(BigFloat, n)
        for _ in 1:iters
            y = [20 * shift * x[s+1] - sum((diagonal20(p, s) * x[s+1],
                     -5 * sum(x[(s⊻(1<<j))+1] for j in 0:p-1))) for s in 0:n-1]
            x = y / maximum(y)
        end
        [BigInt(round(v * big(10)^digits)) for v in x]
    end
end

"Largest `alam` with `alam / 10^k ≤ (H v)(s) / v(s)` for all `s` (exact)."
function cw_bound(p::Int, v::Vector{BigInt}, k::Int)
    @assert all(>(0), v)
    r = minimum(apply20(p, v, s) // (20 * v[s+1]) for s in 0:2^p-1)
    floor(BigInt, r * big(10)^k), r
end

# ---------------------------------------------------------------- integer moments

"The integer bond matrix B = -20 Z⊗Z - (5X + Z)⊗1, index (a,b) ↦ 2a + b + 1."
function bond_matrix()
    Z = BigInt[1 0; 0 -1]
    X = BigInt[0 1; 1 0]
    I2 = BigInt[1 0; 0 1]
    -20 * kron(Z, Z) - kron(5 * X + Z, I2)
end

"The five transfer blocks (T, F', F, E₂, E₃) of the tensor A = (A₀, A₁)."
function blocks(A::Vector{Matrix{BigInt}})
    B = bond_matrix()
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

"Binary digits of `a` after the leading one, most significant first."
bits_of(a::Int) = [c == '1' for c in string(a, base = 2)[2:end]]

"Exact moments (N, E, S) of the ring state on L ≥ 4 sites for 20 H."
function moments(A::Vector{Matrix{BigInt}}, L::Int)
    Tm, Fp, F, E2, E3 = blocks(A)
    pmul((P, K), (Q, M)) = (P * Q, P * M + K * Q)
    acc = (Tm, Fp)
    for bit in bits_of(L - 3)
        acc = pmul(acc, acc)
        bit && (acc = pmul(acc, (Tm, Fp)))
    end
    P, K = acc
    PT = P * Tm
    (tr(PT * Tm * Tm), L * tr(Fp * PT), L * (tr(E2 * PT) + 2 * tr(E3 * P) + tr(F * K)))
end

# ---------------------------------------------------------------- decimals

"The decimal `n / 10^k` as text."
function dec(n::BigInt, k::Int)
    s = string(abs(n))
    s = lpad(s, k + 1, '0')
    body = k == 0 ? s : s[1:end-k] * "." * s[end-k+1:end]
    n < 0 ? "-" * body : body
end

"The decimal `n / 10^k` as a Lean term (negative numerals in parentheses)."
ldec(n::BigInt, k::Int) = n < 0 ? "(" * dec(n, k) * ")" : dec(n, k)

"Round `x > 0` up to `sig` significant digits: returns `(n, k)` with `x ≤ n / 10^k`."
function round_up(x::Rational{BigInt}, sig::Int)
    @assert x > 0
    k = 0
    while x * big(10)^k < big(10)^(sig - 1)
        k += 1
    end
    (ceil(BigInt, x * big(10)^k), k)
end

"An exact integer for the JSON record: its digits, or its size when it is very long."
exact_string(x::BigInt) =
    ndigits(x) <= 4000 ? string(x) : "omitted ($(ndigits(x)) decimal digits; rerun to obtain)"

"The Lean list of the bits, wrapped."
wrap_bits(bits) = "      [" * lstrip(wrap([b ? "true" : "false" for b in bits], "       ")) * "]"

"Break a list of items into lines of at most `width` characters with the given indent."
function wrap(items::Vector{String}, indent::String; width = 100)
    lines = String[]
    cur = indent
    for (i, it) in enumerate(items)
        piece = it * (i < length(items) ? "," : "")
        if textwidth(cur) + textwidth(piece) + 2 > width && cur != indent
            push!(lines, rstrip(cur))
            cur = indent
        end
        cur *= (cur == indent ? "" : " ") * piece
    end
    push!(lines, rstrip(cur))
    join(lines, "\n")
end

# ---------------------------------------------------------------- main

function main(args)
    mps = JSON3.read(read(args[1], String))
    out_lean, out_json = args[2], args[3]
    Ls = parse.(Int, args[4:end])
    A = [reduce(vcat, [parse.(BigInt, collect(row))' for row in mps[key]]) for key in (:A0, :A1)]
    D = size(A[1], 1)
    @assert D == 2
    p = 6
    v = cw_vector(p)
    kcw = 12
    alam, rmin = cw_bound(p, v, kcw)
    lam, den = 20 * alam, big(10)^kcw
    @assert all(lam * v[s+1] <= den * apply20(p, v, s) for s in 0:2^p-1)
    a = alam // big(10)^kcw
    @printf("Collatz–Wielandt, p = %d: min ratio %.15f, bound %s\n", p, Float64(rmin),
        dec(alam, kcw))
    io = IOBuffer()
    println(io, """/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.IsingMPS

/-!
# A matrix-product ground-state theorem for the Ising ring, checked by the kernel

For the Ising ring `H_L = -∑ⱼ ZⱼZⱼ₊₁ - (1/4) ∑ⱼ Xⱼ - (1/20) ∑ⱼ Zⱼ` on `L` sites and the
translation-invariant ring matrix-product state `ψ_L = ringMPS tensor L` of bond dimension 2
with the integer tensor `tensorZ`, the theorems `ground_state_L` state, with no hypothesis:
there is a level `m₀` more than `0.392` below every other level, `lower ≤ E₀(L) ≤ upper`,
and the weight of `ψ_L` outside the ground state is at most `w ‖ψ_L‖²`.

Inputs, all proved in Lean:

* the gap, `CertifiedGroundStates.Ising.gapGT` (spacetime bootstrap, seed checked by the kernel);
* the lower bound `spectrum6_ge` on the ring of 6 sites, from the Collatz–Wielandt vector
  `cwVector6` and the kernel check `cw6`;
* the trial bounds `trial_L`, from the integer moments of `ψ_L` evaluated by the kernel
  (`CertifiedGroundStates.Ising.trialBounds_of_check`).

This file is written by `code/rigorous-rg/scripts/ising_ground_state_lean.jl`, which
chooses the constants; Lean rechecks every one of them (`decide +kernel` for the integer checks,
`norm_num` for the decimal arithmetic). No `native_decide`.
-/

open Matrix

namespace CertifiedGroundStates.Ising

open CertifiedGaps CertifiedGaps.Spectral ListMat

/-- The integer tensor of the trial state: `tensorZ 0` for spin up (`Z = 1`), `tensorZ 1` for
spin down. -/
def tensorZ : Fin 2 → Matrix (Fin 2) (Fin 2) ℤ :=
  ![!![$(A[1][1,1]), $(A[1][1,2]); $(A[1][2,1]), $(A[1][2,2])],
    !![$(A[2][1,1]), $(A[2][1,2]); $(A[2][2,1]), $(A[2][2,2])]]

/-- The tensor with real entries; the trial state on `L` sites is `ringMPS tensor L`, with
amplitudes `Tr (tensor (s 0) * ⋯ * tensor (s (L - 1)))`. -/
def tensor : Fin 2 → Matrix (Fin 2) (Fin 2) ℝ := realTensor tensorZ

/-! ### The ring of 6 sites -/

/-- A positive integer vector on the 64 configurations of the ring of 6 sites, close to the
ground state (entry `s` at the configuration whose spin at site `j` is bit `j` of `s`). -/
def cwVector6 : List ℤ := [
$(wrap(string.(v), "  "))]

/-- The entrywise inequality `a v ≤ H v`, `a = $(dec(alam, kcw))`, checked by the kernel. -/
theorem cw6 : cwCheck 6 cwVector6 ($lam) $den = true := by
  decide +kernel

/-- Every eigenvalue of the ring of 6 sites is at least `$(dec(alam, kcw))`. -/
theorem spectrum6_ge (m : Fin 6 → Fin 2) : ($(ldec(alam, kcw)) : ℝ) ≤ model.spectrum 6 m := by
  have h := spectrum_ge_of_cwCheck (by norm_num) cw6 m
  refine le_trans (le_of_eq ?_) h
  norm_num""")
    records = Any[]
    for L in Ls
        N, E, S = moments(A, L)
        @assert N > 0
        ke = 9
        dE = big(10)^ke
        elo = floor(BigInt, (E // (20 * N)) * dE)
        ehi = elo + 1
        var = (S // N - (E // N)^2) // 400
        Vn, kV = round_up(var, 4)
        dV = big(10)^kV
        @assert elo * (20 * N) <= E * dE <= ehi * (20 * N)
        @assert (S * N - E * E) * dV <= Vn * (400 * N * N)
        ehi_q, elo_q, V_q = ehi // dE, elo // dE, Vn // dV
        t0 = ehi_q - (L // p) * a
        @assert t0 > 0
        tn, kt = round_up(t0, 3)
        t = tn // big(10)^kt
        @assert t < GAP
        lower = floor(BigInt, (elo_q - V_q / (GAP - t)) * dE)
        wn, kw = round_up(V_q / (GAP * (GAP - t)), 4)
        bits = bits_of(L - 3)
        @printf("L = %d: E0 in [%s, %s], variance <= %s, t = %s, weight <= %s\n", L,
            dec(lower, ke), dec(ehi, ke), dec(Vn, kV), dec(tn, kt), dec(wn, kw))
        push!(records, Dict("L" => L, "N" => exact_string(N), "E20" => exact_string(E),
            "S20" => exact_string(S),
            "e_lo" => dec(elo, ke), "e_hi" => dec(ehi, ke), "V" => dec(Vn, kV),
            "t" => dec(tn, kt), "lower" => dec(lower, ke), "upper" => dec(ehi, ke),
            "weight" => dec(wn, kw)))
        println(io, """

/-! ### $L sites -/

/-- Energy and variance of the trial state on $L sites, from the integer moments evaluated
by the kernel: `$(dec(elo, ke)) ≤ ⟨H⟩ ≤ $(dec(ehi, ke))`,
`⟨H²⟩ - ⟨H⟩² ≤ $(dec(Vn, kV))`. -/
theorem trial_$L : TrialBounds $L (ringMPS tensor $L) $(ldec(elo, ke)) $(ldec(ehi, ke))
    $(ldec(Vn, kV)) := by
  have hc : trialCheck tensorZ finProdFinEquiv ($(L - 4) + 4)
$(wrap_bits(bits))
      ($elo) ($ehi) $dE $Vn
      $dV = true := by
    decide +kernel
  have h : TrialBounds $L (ringMPS tensor $L)
      ((($elo : ℤ) : ℝ) / ($dE : ℤ))
      ((($ehi : ℤ) : ℝ) / ($dE : ℤ)) ((($Vn : ℤ) : ℝ) / ($dV : ℤ)) :=
    trialBounds_of_check tensorZ finProdFinEquiv $(L - 4) _ (by decide +kernel) (by norm_num)
      (by norm_num) hc
  convert h using 1 <;> norm_num

/-- **$L sites.** `$(dec(lower, ke)) ≤ E₀($L) ≤ $(dec(ehi, ke))`,
and the weight of the trial state outside the ground state is at most `$(dec(wn, kw))`. -/
theorem certified_$L : Certified $L (ringMPS tensor $L) $(ldec(lower, ke))
    $(ldec(ehi, ke)) $(ldec(wn, kw)) :=
  certified_of_bounds (p := 6) (t := $(ldec(tn, kt))) (by norm_num) (by norm_num) (by decide)
    (by norm_num) (by decide) spectrum6_ge trial_$L (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-- **The ground state of the Ising ring of $L sites**, written out: the level `m₀` lies
more than `0.392` below every other level,
`$(dec(lower, ke)) ≤ E₀ ≤ $(dec(ehi, ke))`,
and the matrix-product state `ψ = ringMPS tensor $L` is nonzero with weight at most
`$(dec(wn, kw)) ‖ψ‖²` outside the ground state (`eigWeight … ψ m₀ = |⟨φ₀, ψ⟩|²` for the unit
eigenvector `φ₀` of the level `m₀`). -/
theorem ground_state_$L :
    ∃ m₀ : Fin $L → Fin 2,
      (∀ m, m ≠ m₀ → (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum $L m₀ + 0.392 <
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum $L m) ∧
      $(ldec(lower, ke)) ≤
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum $L m₀ ∧
      (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum $L m₀ ≤
        $(ldec(ehi, ke)) ∧
      nsq (ringMPS tensor $L) -
          eigWeight ((IsingLongitudinal.model (1 / 4) (1 / 20)).hamiltonian_isHermitian $L)
            (ringMPS tensor $L) m₀ ≤
        $(ldec(wn, kw)) * nsq (ringMPS tensor $L) ∧
      0 < nsq (ringMPS tensor $L) :=
  certified_$L""")
    end
    println(io, "\nend CertifiedGroundStates.Ising\n")
    for L in Ls
        println(io, "#print axioms CertifiedGroundStates.Ising.ground_state_$L")
    end
    write(out_lean, String(take!(io)))
    open(out_json, "w") do f
        JSON3.pretty(f, Dict(
            "kind" => "exact integer moments and decimal bounds (rechecked by the Lean kernel)",
            "model" => "Ising ring, g = 1//4, h = 1//20; N = <psi|psi>, E20 = <psi|20H|psi>, " *
                       "S20 = |20H psi|^2",
            "gap" => "392//1000",
            "A0" => [string.(A[1][i, :]) for i in 1:D], "A1" => [string.(A[2][i, :]) for i in 1:D],
            "collatz_wielandt" => Dict("p" => p, "vector" => string.(v),
                "lower_bound" => dec(alam, kcw)),
            "lengths" => records))
    end
end

main(ARGS)
