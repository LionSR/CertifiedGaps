/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import CertifiedGaps.Models.SpinOneDimerized
import CertifiedGaps.Heisenberg.SzBridge
import CertifiedGaps.Ring.Variational
import CertifiedGaps.Spectral.FunctionalCalculus
import CertifiedGaps.ChainCheck
import Leaderboard.Record
import Leaderboard.Unconditional.SpinOneDimerizedData

/-!
# Unconditional one-sided seed for the dimerized spin-1 Heisenberg chain (`δ = 9/10`)

Proves `seedBounds_d9_10 : SeedBounds (SpinOneDimerized.model (9 / 10)).spectrum 2 (29 / 8)
6357393e-8 12310622e-8` unconditionally inside Lean 4 (zero `sorry`, standard axioms only).

## Proof overview

1. **Rotated `S^z` integer stoquastic frame:** On each two-spin cell `Fin 3 × Fin 3`, the unitary
   `cellU = szBasis ⊗ (rotYMat * szBasis)` conjugates BOTH the intra-cell weak bond `(1 - δ)` and
   the inter-cell strong bond `(1 + δ)` to the exact integer matrix `stoqExchangeZ` whose
   off-diagonal entries are in `{-1, 0}`. Shifting gives `P_L = 20 L I - 10 H_stoq(L)` with
   natural entries and row sums at most `60 L`.
2. **Upper bound on the 4-spin (81-state) ring (`partition_le`):** `traceCheck_d9_10` squares
   `D T₄(-a(p₀ - P₂))` six times on packed rows with upward rounding.
3. **Lower bound on the 8-spin (6,561-state) ring (`lt_partition`):** `rayleighCheck_d9_10`
   verifies one integer Rayleigh quotient `κ₁ ‖v‖² < κ₂ ⟨v, P₄ v⟩`.
4. **One-sided purity reduction (`purities_of_oneSided`):** Reflection positivity gives
   `Z₄(β) ≤ Z₂(β)²`, turning the two one-sided bounds into lower bounds on `P_s(2, 29/8)` and
   `P_τ(4, 29/8)`.
-/

open Matrix Real CertifiedGaps CertifiedGaps.Spectral
open scoped Kronecker

namespace Leaderboard.Unconditional.SpinOneDimerized

open SpinOneDimerizedData

/-! ### Forced evaluation, folds, and ternary sums -/

@[simp] theorem seq_eq {α : Type} (n : ℕ) (f : ℕ → α) : seq n f = f n := by
  cases n <;> rfl

@[simp] theorem mapSeq_eq {α : Type} (f : ℕ → ℕ) (l : List ℕ) (k : List ℕ → α) :
    mapSeq f l k = k (l.map f) := by
  induction l generalizing k with
  | nil => rfl
  | cons a t ih => simp [mapSeq, ih]

theorem foldl_add_eq_sum {β : Type*} [AddCommMonoid β] (f : ℕ → β) (b : β) (N : ℕ) :
    (List.range N).foldl (fun a s ↦ a + f s) b = b + ∑ s ∈ Finset.range N, f s := by
  induction N generalizing b with
  | zero => simp
  | succ N ih =>
    rw [List.range_succ, List.foldl_append, ih, Finset.sum_range_succ]
    simp [add_assoc]

theorem sumT_eq (f : ℕ → ℕ) (n lo : ℕ) :
    sumT f n lo = ∑ s ∈ Finset.range (3 ^ n), f (lo + s) := by
  induction n generalizing lo with
  | zero => simp [sumT]
  | succ n ih =>
    rw [sumT, ih, ih, ih]
    have hpow : 3 ^ (n + 1) = 3 ^ n + 3 ^ n + 3 ^ n := by rw [pow_succ]; ring
    rw [hpow, Finset.sum_range_add, Finset.sum_range_add]
    congr 1
    · congr 1
      refine Finset.sum_congr rfl fun s _ ↦ ?_
      rw [add_assoc]
    · refine Finset.sum_congr rfl fun s _ ↦ ?_
      congr 1; ring

theorem getD_of_lt {l : List ℕ} {i : ℕ} (h : i < l.length) : l.getD i 0 = l[i] := by
  simp [List.getD, h]

/-! ### Base-3 configurations and encoding -/

/-- Spin-1 configurations on `N` sites. -/
abbrev Cfg3 (N : ℕ) := Fin N → Fin 3

/-- Base-3 index `∑ j, (σ j).val * 3^j` of a configuration `σ : Cfg3 N`. -/
def encode3 {N : ℕ} (σ : Cfg3 N) : ℕ := (finFunctionFinEquiv σ : ℕ)

theorem encode3_lt {N : ℕ} (σ : Cfg3 N) : encode3 σ < 3 ^ N :=
  (finFunctionFinEquiv σ).2

theorem encode3_div_mod {N : ℕ} (σ : Cfg3 N) (j : Fin N) :
    encode3 σ / 3 ^ (j : ℕ) % 3 = (σ j).val := by
  have h := finFunctionFinEquiv_symm_apply_val (finFunctionFinEquiv σ) j
  rw [Equiv.symm_apply_apply] at h
  exact h.symm

theorem encode3_injective {N : ℕ} : Function.Injective (encode3 (N := N)) :=
  fun _ _ h ↦ finFunctionFinEquiv.injective (Fin.ext h)

theorem sum_encode3 {N : ℕ} {β : Type*} [AddCommMonoid β] (F : ℕ → β) :
    ∑ σ : Cfg3 N, F (encode3 σ) = ∑ s ∈ Finset.range (3 ^ N), F s := by
  rw [← Fin.sum_univ_eq_sum_range]
  exact Equiv.sum_comp finFunctionFinEquiv (fun s : Fin (3 ^ N) ↦ F s)

theorem sum_base_lt {X : ℕ} (f : ℕ → ℕ) (hf : ∀ j, f j < X) (N : ℕ) :
    ∑ j ∈ Finset.range N, f j * X ^ j < X ^ N := by
  induction N with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ, pow_succ]
    have := hf k
    calc _ < X ^ k + f k * X ^ k := by omega
      _ = (f k + 1) * X ^ k := by ring
      _ ≤ X * X ^ k := Nat.mul_le_mul_right _ this
      _ = X ^ k * X := by ring

theorem digit_sum {X : ℕ} (hX : 0 < X) (f : ℕ → ℕ) (hf : ∀ j, f j < X) (N k : ℕ) (hk : k < N) :
    (∑ j ∈ Finset.range N, f j * X ^ j) / X ^ k % X = f k := by
  obtain ⟨m, rfl⟩ : ∃ m, N = k + (m + 1) := ⟨N - k - 1, by omega⟩
  have hlow := sum_base_lt f hf k
  rw [Finset.sum_range_add, Finset.sum_range_succ']
  have e : ∑ j ∈ Finset.range m, f (k + (j + 1)) * X ^ (k + (j + 1)) =
      X ^ k * (X * ∑ j ∈ Finset.range m, f (k + (j + 1)) * X ^ j) := by
    simp only [Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ ↦ by ring
  rw [e, show ∀ a b c : ℕ, a + (X ^ k * b + f (k + 0) * X ^ (k + 0)) =
      a + X ^ k * (b + f k) from fun a b c ↦ by simp; ring,
    Nat.add_mul_div_left _ _ (by positivity), Nat.div_eq_of_lt hlow, zero_add, Nat.mul_add_mod,
    Nat.mod_eq_of_lt (hf k)]
  all_goals exact 0

theorem nat_eq_of_base3_digits {N a b : ℕ} (ha : a < 3 ^ N) (hb : b < 3 ^ N)
    (h : ∀ j < N, a / 3 ^ j % 3 = b / 3 ^ j % 3) : a = b := by
  induction N generalizing a b with
  | zero => simp at ha hb; omega
  | succ N ih =>
    have h0 : a % 3 = b % 3 := by simpa using h 0 (Nat.zero_lt_succ N)
    have ha' : a / 3 < 3 ^ N := by
      rw [Nat.div_lt_iff_lt_mul (by norm_num)]
      simpa [pow_succ] using ha
    have hb' : b / 3 < 3 ^ N := by
      rw [Nat.div_lt_iff_lt_mul (by norm_num)]
      simpa [pow_succ] using hb
    have hq : a / 3 = b / 3 := ih ha' hb' fun j hj ↦ by
      have := h (j + 1) (by omega)
      simpa [Nat.div_div_eq_div_mul, pow_succ', mul_comm] using this
    omega

theorem encode3_eq_sum {N : ℕ} (σ : Cfg3 N) :
    encode3 σ = ∑ i : Fin N, (σ i).val * 3 ^ (i : ℕ) := by
  set f : ℕ → ℕ := fun j ↦ if hj : j < N then (σ ⟨j, hj⟩).val else 0
  have hf : ∀ j, f j < 3 := fun j ↦ by
    simp only [f]; split_ifs with hj
    · exact (σ ⟨j, hj⟩).2
    · norm_num
  have hsum_eq : ∑ i : Fin N, (σ i).val * 3 ^ (i : ℕ) = ∑ j ∈ Finset.range N, f j * 3 ^ j := by
    rw [← Fin.sum_univ_eq_sum_range]
    refine Finset.sum_congr rfl fun i _ ↦ ?_
    simp [f, i.2]
  rw [hsum_eq]
  refine nat_eq_of_base3_digits (encode3_lt σ) (sum_base_lt f hf N) fun j hj ↦ ?_
  rw [digit_sum (by norm_num) f hf N j hj, encode3_div_mod σ ⟨j, hj⟩]
  simp [f, hj]

/-- Raise spin `j` by `+1` (clamped at `2`). -/
def raiseAt {N : ℕ} (j : Fin N) (σ : Cfg3 N) : Cfg3 N :=
  Function.update σ j ⟨min 2 ((σ j).val + 1), by omega⟩

/-- Lower spin `j` by `-1` (clamped at `0`). -/
def lowerAt {N : ℕ} (j : Fin N) (σ : Cfg3 N) : Cfg3 N :=
  Function.update σ j ⟨(σ j).val - 1, by omega⟩

/-- Raise both spins `j` and `k` by `+1`. -/
def raisePair {N : ℕ} (j k : Fin N) (σ : Cfg3 N) : Cfg3 N :=
  raiseAt k (raiseAt j σ)

/-- Lower both spins `j` and `k` by `-1`. -/
def lowerPair {N : ℕ} (j k : Fin N) (σ : Cfg3 N) : Cfg3 N :=
  lowerAt k (lowerAt j σ)

theorem encode3_raiseAt {N : ℕ} {j : Fin N} {σ : Cfg3 N} (hj : (σ j).val < 2) :
    encode3 (raiseAt j σ) = encode3 σ + 3 ^ (j : ℕ) := by
  rw [encode3_eq_sum, encode3_eq_sum]
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ j),
    ← Finset.add_sum_erase _ _ (Finset.mem_univ j)]
  have hrest : ∑ i ∈ Finset.univ.erase j, (raiseAt j σ i).val * 3 ^ (i : ℕ) =
      ∑ i ∈ Finset.univ.erase j, (σ i).val * 3 ^ (i : ℕ) :=
    Finset.sum_congr rfl fun i hi ↦ by
      rw [raiseAt, Function.update_of_ne (Finset.ne_of_mem_erase hi)]
  rw [hrest, raiseAt, Function.update_self]
  dsimp only
  have : min 2 ((σ j).val + 1) = (σ j).val + 1 := by omega
  rw [this]; ring

theorem encode3_lowerAt {N : ℕ} {j : Fin N} {σ : Cfg3 N} (hj : 0 < (σ j).val) :
    encode3 (lowerAt j σ) + 3 ^ (j : ℕ) = encode3 σ := by
  rw [encode3_eq_sum, encode3_eq_sum]
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ j),
    ← Finset.add_sum_erase _ _ (Finset.mem_univ j)]
  have hrest : ∑ i ∈ Finset.univ.erase j, (lowerAt j σ i).val * 3 ^ (i : ℕ) =
      ∑ i ∈ Finset.univ.erase j, (σ i).val * 3 ^ (i : ℕ) :=
    Finset.sum_congr rfl fun i hi ↦ by
      rw [lowerAt, Function.update_of_ne (Finset.ne_of_mem_erase hi)]
  rw [hrest, lowerAt, Function.update_self]
  dsimp only
  have h1 : ((σ j).val - 1) * 3 ^ (j : ℕ) + 3 ^ (j : ℕ) = (σ j).val * 3 ^ (j : ℕ) := by
    have : (σ j).val - 1 + 1 = (σ j).val := by omega
    calc ((σ j).val - 1) * 3 ^ (j : ℕ) + 3 ^ (j : ℕ)
        = ((σ j).val - 1 + 1) * 3 ^ (j : ℕ) := by ring
      _ = (σ j).val * 3 ^ (j : ℕ) := by rw [this]
  linarith

theorem encode3_raisePair {N : ℕ} {j k : Fin N} (hjk : j ≠ k) {σ : Cfg3 N}
    (hj : (σ j).val < 2) (hk : (σ k).val < 2) :
    encode3 (raisePair j k σ) = encode3 σ + 3 ^ (j : ℕ) + 3 ^ (k : ℕ) := by
  rw [raisePair, encode3_raiseAt, encode3_raiseAt hj]
  rw [raiseAt, Function.update_of_ne hjk.symm]
  exact hk

theorem encode3_lowerPair {N : ℕ} {j k : Fin N} (hjk : j ≠ k) {σ : Cfg3 N}
    (hj : 0 < (σ j).val) (hk : 0 < (σ k).val) :
    encode3 (lowerPair j k σ) = encode3 σ - 3 ^ (j : ℕ) - 3 ^ (k : ℕ) := by
  have h1 : encode3 (lowerAt j σ) + 3 ^ (j : ℕ) = encode3 σ := encode3_lowerAt hj
  have h2 : encode3 (lowerPair j k σ) + 3 ^ (k : ℕ) = encode3 (lowerAt j σ) := by
    rw [lowerPair]
    refine encode3_lowerAt ?_
    rw [lowerAt, Function.update_of_ne hjk.symm]
    exact hk
  omega

/-! ### Packed rows and `traceCheck` soundness -/

/-- Packed base-`X` row representation of a natural matrix `A` on `Cfg3 N`. -/
def Rep {N : ℕ} (X : ℕ) (R : List ℕ) (A : Matrix (Cfg3 N) (Cfg3 N) ℕ) : Prop :=
  ∀ σ, R.getD (encode3 σ) 0 = ∑ τ, A σ τ * X ^ encode3 τ

theorem digit_row {N W : ℕ} (a : Cfg3 N → ℕ) (ha : ∀ τ, a τ < 2 ^ W) (ρ : Cfg3 N) :
    (∑ τ, a τ * (2 ^ W) ^ encode3 τ) >>> (W * encode3 ρ) % 2 ^ W = a ρ := by
  classical
  set f : ℕ → ℕ := fun s ↦ if h : s < 3 ^ N then a (finFunctionFinEquiv.symm ⟨s, h⟩) else 0
  have hfe (τ : Cfg3 N) : f (encode3 τ) = a τ := by
    simp only [f, encode3_lt τ, dite_true]
    congr 1
    exact finFunctionFinEquiv.symm_apply_apply τ
  have hf (s : ℕ) : f s < 2 ^ W := by
    simp only [f]; split_ifs
    · exact ha _
    · positivity
  have : ∑ τ, a τ * (2 ^ W) ^ encode3 τ = ∑ s ∈ Finset.range (3 ^ N), f s * (2 ^ W) ^ s := by
    rw [← sum_encode3 (N := N) (fun s ↦ f s * (2 ^ W) ^ s)]
    simp only [hfe]
  rw [this, Nat.shiftRight_eq_div_pow, pow_mul, digit_sum (by positivity) f hf _ _ (encode3_lt ρ),
    hfe]

/-- Row sums at most `b`. -/
def RowLe {N : ℕ} (A : Matrix (Cfg3 N) (Cfg3 N) ℕ) (b : ℕ) : Prop :=
  ∀ σ, ∑ τ, A σ τ ≤ b

theorem RowLe.entry {N : ℕ} {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} {b : ℕ} (h : RowLe A b) (σ τ) :
    A σ τ ≤ b :=
  (Finset.single_le_sum (f := A σ) (fun _ _ ↦ Nat.zero_le _) (Finset.mem_univ τ)).trans (h σ)

theorem RowLe.mul {N : ℕ} {A B : Matrix (Cfg3 N) (Cfg3 N) ℕ} {a b : ℕ}
    (hA : RowLe A a) (hB : RowLe B b) : RowLe (A * B) (a * b) := fun σ ↦ by
  simp only [Matrix.mul_apply]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum]
  calc ∑ ρ, A σ ρ * ∑ τ, B ρ τ ≤ ∑ ρ, A σ ρ * b :=
        Finset.sum_le_sum fun ρ _ ↦ Nat.mul_le_mul_left _ (hB ρ)
    _ = (∑ ρ, A σ ρ) * b := by rw [Finset.sum_mul]
    _ ≤ a * b := Nat.mul_le_mul_right _ (hA σ)

theorem Rep.sq {N W : ℕ} {R : List ℕ} {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} (h : Rep (2 ^ W) R A)
    (hl : R.length = 3 ^ N) {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) :
    Rep (2 ^ W) (R.map (sqRow N W R)) (A * A) := fun σ ↦ by
  have hlt : encode3 σ < R.length := hl ▸ encode3_lt σ
  rw [getD_of_lt (by simpa using hlt), List.getElem_map, ← getD_of_lt hlt, h σ, sqRow, sumT_eq]
  simp only [zero_add]
  rw [← sum_encode3 (N := N) (fun k ↦ ((∑ τ, A σ τ * (2 ^ W) ^ encode3 τ) >>> (W * k) % 2 ^ W) *
    R.getD k 0)]
  simp only [digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb), h _, Matrix.mul_apply,
    Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ ↦ Finset.sum_congr rfl fun _ _ ↦ by ring

theorem Rep.traceSq {N W : ℕ} {R : List ℕ} {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} (h : Rep (2 ^ W) R A)
    {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) : traceSq N W R = trace (A * A) := by
  simp only [SpinOneDimerizedData.traceSq, seq_eq, sumT_eq, zero_add, trace, Matrix.diag,
    Matrix.mul_apply]
  rw [← sum_encode3 (N := N) (fun i ↦ ∑ k ∈ Finset.range (3 ^ N), _)]
  refine Finset.sum_congr rfl fun σ _ ↦ ?_
  rw [← sum_encode3 (N := N) (fun k ↦ (R.getD (encode3 σ) 0 >>> (W * k) % 2 ^ W) *
    (R.getD k 0 >>> (W * encode3 σ) % 2 ^ W))]
  refine Finset.sum_congr rfl fun ρ _ ↦ ?_
  rw [h σ, h ρ, digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb),
    digit_row (A ρ) (fun τ ↦ (hA.entry ρ τ).trans_lt hb)]

theorem Rep.round {N W : ℕ} {R : List ℕ} {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} (h : Rep (2 ^ W) R A)
    (hl : R.length = 3 ^ N) {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) (e : ℕ) :
    Rep (2 ^ W) (R.map (roundRow N W e)) (A.map (· / 2 ^ e + 1)) := fun σ ↦ by
  have hlt : encode3 σ < R.length := hl ▸ encode3_lt σ
  rw [getD_of_lt (by simpa using hlt), List.getElem_map, ← getD_of_lt hlt, h σ, roundRow, sumT_eq]
  simp only [zero_add]
  rw [← sum_encode3 (N := N) (fun k ↦ ((∑ τ, A σ τ * (2 ^ W) ^ encode3 τ) >>> (W * k) % 2 ^ W /
    2 ^ e + 1) * 2 ^ (W * k))]
  simp only [digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb), Matrix.map_apply, pow_mul]

theorem RowLe.round {N : ℕ} {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} {b : ℕ} (hA : RowLe A b) (e : ℕ) :
    RowLe (A.map (· / 2 ^ e + 1)) (b / 2 ^ e + 3 ^ N) := fun σ ↦ by
  simp only [Matrix.map_apply, Finset.sum_add_distrib]
  refine Nat.add_le_add ?_ (by simp)
  rw [Nat.le_div_iff_mul_le (by positivity), Finset.sum_mul]
  exact (Finset.sum_le_sum fun τ _ ↦ Nat.div_mul_le_self _ _).trans (hA σ)

theorem pow_entry_le {N : ℕ} {A B : Matrix (Cfg3 N) (Cfg3 N) ℕ} {c : ℕ}
    (h : ∀ σ τ, A σ τ ≤ c * B σ τ) (m : ℕ) (σ τ : Cfg3 N) :
    (A ^ m) σ τ ≤ c ^ m * (B ^ m) σ τ := by
  induction m generalizing τ with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, pow_succ, pow_succ, Matrix.mul_apply, Matrix.mul_apply, Finset.mul_sum]
    refine Finset.sum_le_sum fun ρ _ ↦ (Nat.mul_le_mul (ih ρ) (h ρ τ)).trans (le_of_eq (by ring))

theorem trace_pow_le {N W τ : ℕ} (es : List ℕ) {E b : ℕ} {R : List ℕ}
    {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} (h : Rep (2 ^ W) R A) (hl : R.length = 3 ^ N)
    (hA : RowLe A b) (hc : powCheck N W τ es E b R = true) :
    trace (A ^ 2 ^ (es.length + 1)) * 2 ^ E ≤ τ := by
  induction es generalizing E b R A with
  | nil =>
    simp only [powCheck, Bool.and_eq_true, decide_eq_true_eq] at hc
    rw [List.length_nil, zero_add, pow_one, sq, ← h.traceSq hA hc.1]
    exact hc.2
  | cons e es ih =>
    simp only [powCheck, mapSeq_eq, seq_eq, Bool.and_eq_true, decide_eq_true_eq] at hc
    obtain ⟨⟨h1, h2⟩, h3⟩ := hc
    have hsq := h.sq hl hA h2
    have hsl : (R.map (sqRow N W R)).length = 3 ^ N := by simpa using hl
    have := ih (hsq.round hsl (hA.mul hA) h1 e) (by simpa using hl) ((hA.mul hA).round e) h3
    refine le_trans ?_ this
    rw [List.length_cons, pow_succ' 2 (es.length + 1), pow_mul A, sq A]
    generalize 2 ^ (es.length + 1) = m
    have hm : trace ((A * A) ^ m) ≤ (2 ^ e) ^ m * trace (((A * A).map (· / 2 ^ e + 1)) ^ m) := by
      rw [trace, trace, Finset.mul_sum]
      refine Finset.sum_le_sum fun σ _ ↦ pow_entry_le (fun σ τ ↦ ?_) _ σ σ
      rw [Matrix.map_apply]
      exact (Nat.lt_mul_div_succ _ (by positivity)).le
    calc _ ≤ (2 ^ e) ^ m * trace (((A * A).map (· / 2 ^ e + 1)) ^ m) * 2 ^ E :=
          Nat.mul_le_mul_right _ hm
      _ = _ := by rw [← pow_mul, pow_add]; ring

/-! ### The nonnegative integer matrix `Pmat` -/

/-- The nonnegative integer matrix `P = L(w0 + w1)I - q H_stoq(L)` on `Cfg3 N` (`N = 2L`). -/
def Pmat (w0 w1 N : ℕ) : Matrix (Cfg3 N) (Cfg3 N) ℕ := fun σ τ ↦
  (if τ = σ then pdiag w0 w1 N (encode3 σ) else 0) +
    ∑ j : Fin N,
      (if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 ∧ τ = raisePair j (finRotate N j) σ then
        bondW w0 w1 j else 0) +
    ∑ j : Fin N,
      (if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val ∧ τ = lowerPair j (finRotate N j) σ then
        bondW w0 w1 j else 0)

theorem pOffDiag_encode {w0 w1 N : ℕ} (hN : 2 ≤ N) (f : ℕ → ℕ) (σ : Cfg3 N) :
    pOffDiag w0 w1 N f (encode3 σ) =
      ∑ j : Fin N,
        ((if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 then
            bondW w0 w1 j * f (encode3 (raisePair j (finRotate N j) σ)) else 0) +
         (if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val then
            bondW w0 w1 j * f (encode3 (lowerPair j (finRotate N j) σ)) else 0)) := by
  have hstep : pOffDiag w0 w1 N f (encode3 σ) =
      (List.range N).foldl (fun acc j ↦ acc +
        ((if (encode3 σ / 3 ^ j) % 3 < 2 && (encode3 σ / 3 ^ ((j + 1) % N)) % 3 < 2 then
            bondW w0 w1 j * f (encode3 σ + 3 ^ j + 3 ^ ((j + 1) % N)) else 0) +
         (if 0 < (encode3 σ / 3 ^ j) % 3 && 0 < (encode3 σ / 3 ^ ((j + 1) % N)) % 3 then
            bondW w0 w1 j * f (encode3 σ - 3 ^ j - 3 ^ ((j + 1) % N)) else 0))) 0 := by
    simp [pOffDiag, add_assoc]
  rw [hstep, foldl_add_eq_sum, zero_add, ← Fin.sum_univ_eq_sum_range]
  refine Finset.sum_congr rfl fun j _ ↦ ?_
  have hrot : ((j : ℕ) + 1) % N = (finRotate N j : ℕ) := (val_finRotate_eq_mod j).symm
  have hne : j ≠ finRotate N j := ne_finRotate hN j
  rw [hrot, encode3_div_mod σ j, encode3_div_mod σ (finRotate N j)]
  congr 1
  · by_cases h1 : (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2
    · simp only [h1, and_self, ite_true, Bool.and_eq_true, decide_eq_true_eq]
      rw [encode3_raisePair hne h1.1 h1.2]
    · have hb : (decide ((σ j).val < 2) && decide ((σ (finRotate N j)).val < 2)) = false := by
        rw [Bool.and_eq_false_iff, decide_eq_false_iff_not, decide_eq_false_iff_not]
        exact not_and_or.mp h1
      simp only [h1, ite_false, hb, Bool.false_eq_true]
  · by_cases h2 : 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val
    · simp only [h2, and_self, ite_true, Bool.and_eq_true, decide_eq_true_eq]
      rw [encode3_lowerPair hne h2.1 h2.2]
    · have hb : (decide (0 < (σ j).val) && decide (0 < (σ (finRotate N j)).val)) = false := by
        rw [Bool.and_eq_false_iff, decide_eq_false_iff_not, decide_eq_false_iff_not]
        exact not_and_or.mp h2
      simp only [h2, ite_false, hb, Bool.false_eq_true]

theorem Pmat_mul_apply {w0 w1 N : ℕ} (A : Matrix (Cfg3 N) (Cfg3 N) ℕ) (σ τ : Cfg3 N) :
    (Pmat w0 w1 N * A) σ τ =
      pdiag w0 w1 N (encode3 σ) * A σ τ +
      ∑ j : Fin N,
        ((if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 then
            bondW w0 w1 j * A (raisePair j (finRotate N j) σ) τ else 0) +
         (if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val then
            bondW w0 w1 j * A (lowerPair j (finRotate N j) σ) τ else 0)) := by
  simp only [Matrix.mul_apply, Pmat, add_mul, Finset.sum_add_distrib, ite_mul, zero_mul,
    Finset.sum_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have h1 : (∑ x : Cfg3 N, ∑ j : Fin N,
      (if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 ∧ x = raisePair j (finRotate N j) σ then
        bondW w0 w1 j else 0) * A x τ) =
      ∑ j : Fin N, if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 then
        bondW w0 w1 j * A (raisePair j (finRotate N j) σ) τ else 0 := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    by_cases h : (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2
    · simp only [h, true_and, ite_mul, zero_mul, Finset.sum_ite_eq',
        Finset.mem_univ, ite_true]
    · simp only [← and_assoc, h, false_and, ite_false, zero_mul, Finset.sum_const_zero]
  have h2 : (∑ x : Cfg3 N, ∑ j : Fin N,
      (if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val ∧ x = lowerPair j (finRotate N j) σ then
        bondW w0 w1 j else 0) * A x τ) =
      ∑ j : Fin N, if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val then
        bondW w0 w1 j * A (lowerPair j (finRotate N j) σ) τ else 0 := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    by_cases h : 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val
    · simp only [h, true_and, ite_mul, zero_mul, Finset.sum_ite_eq',
        Finset.mem_univ, ite_true]
    · simp only [← and_assoc, h, false_and, ite_false, zero_mul, Finset.sum_const_zero]
  simp only [ite_mul, zero_mul] at h1 h2
  rw [add_assoc, h1, h2, ← Finset.sum_add_distrib]

theorem pdiag_encode {w0 w1 N : ℕ} (σ : Cfg3 N) :
    pdiag w0 w1 N (encode3 σ) =
      ∑ j : Fin N, bondW w0 w1 j * diagPair (σ j).val (σ (finRotate N j)).val := by
  rw [pdiag, foldl_add_eq_sum, zero_add, ← Fin.sum_univ_eq_sum_range]
  refine Finset.sum_congr rfl fun j _ ↦ ?_
  rw [← val_finRotate_eq_mod, encode3_div_mod, encode3_div_mod]

theorem diagPair_plus_off_le (a b : Fin 3) :
    diagPair a.val b.val + (if a.val < 2 ∧ b.val < 2 then 1 else 0) +
      (if 0 < a.val ∧ 0 < b.val then 1 else 0) ≤ 3 := by
  fin_cases a <;> fin_cases b <;> decide

theorem sum_bondW_even (w0 w1 L : ℕ) :
    ∑ j : Fin (2 * L), bondW w0 w1 j = L * (w0 + w1) := by
  rw [Fin.sum_univ_eq_sum_range]
  induction L with
  | zero => simp
  | succ L ih =>
    have h2 : 2 * (L + 1) = 2 * L + 2 := by ring
    rw [h2, Finset.sum_range_succ, Finset.sum_range_succ, ih]
    have h_even : bondW w0 w1 (2 * L) = w0 := by simp [bondW]
    have h_odd : bondW w0 w1 (2 * L + 1) = w1 := by
      simp only [bondW]; have : (2 * L + 1) % 2 = 1 := by omega
      simp [this]
    rw [h_even, h_odd]; ring

theorem rowLe_Pmat (w0 w1 L : ℕ) : RowLe (Pmat w0 w1 (2 * L)) (3 * L * (w0 + w1)) := fun σ ↦ by
  simp only [Pmat, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have h1 : (∑ x : Cfg3 (2 * L), ∑ j : Fin (2 * L),
      if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 ∧
          x = raisePair j (finRotate (2 * L) j) σ then bondW w0 w1 j else 0) =
      ∑ j : Fin (2 * L), bondW w0 w1 j *
        (if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 then 1 else 0) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    by_cases h : (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2
    · simp only [h, true_and, Finset.sum_ite_eq', Finset.mem_univ, ite_true, mul_one]
    · simp only [← and_assoc, h, false_and, ite_false, Finset.sum_const_zero, mul_zero]
  have h2 : (∑ x : Cfg3 (2 * L), ∑ j : Fin (2 * L),
      if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val ∧
          x = lowerPair j (finRotate (2 * L) j) σ then bondW w0 w1 j else 0) =
      ∑ j : Fin (2 * L), bondW w0 w1 j *
        (if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val then 1 else 0) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    by_cases h : 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val
    · simp only [h, true_and, Finset.sum_ite_eq', Finset.mem_univ, ite_true, mul_one]
    · simp only [← and_assoc, h, false_and, ite_false, Finset.sum_const_zero, mul_zero]
  rw [pdiag_encode, h1, h2, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  calc ∑ j : Fin (2 * L),
          (bondW w0 w1 j * diagPair (σ j).val (σ (finRotate (2 * L) j)).val +
            bondW w0 w1 j * (if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 then 1 else 0) +
            bondW w0 w1 j * (if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val then 1 else 0))
      = ∑ j : Fin (2 * L), bondW w0 w1 j *
          (diagPair (σ j).val (σ (finRotate (2 * L) j)).val +
            (if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 then 1 else 0) +
            (if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val then 1 else 0)) := by
        refine Finset.sum_congr rfl fun j _ ↦ by ring
    _ ≤ ∑ j : Fin (2 * L), bondW w0 w1 j * 3 :=
        Finset.sum_le_sum fun j _ ↦ Nat.mul_le_mul_left _ (diagPair_plus_off_le _ _)
    _ = (∑ j : Fin (2 * L), bondW w0 w1 j) * 3 := by rw [Finset.sum_mul]
    _ = 3 * L * (w0 + w1) := by rw [sum_bondW_even]; ring

def ev {S : Type*} [Semiring S] (x : S) : List ℕ → S
  | [] => 0
  | c :: cs => (c : S) + x * ev x cs

theorem rep_horner {w0 w1 N W c : ℕ} (hN : 2 ≤ N) {R : List ℕ}
    {A : Matrix (Cfg3 N) (Cfg3 N) ℕ} (h : Rep (2 ^ W) R A) :
    Rep (2 ^ W) ((List.range (3 ^ N)).map (hornerRow w0 w1 N W c R))
      (c • 1 + Pmat w0 w1 N * A) := fun σ ↦ by
  have hlt := encode3_lt σ
  rw [getD_of_lt (by simpa using hlt), List.getElem_map, List.getElem_range]
  simp only [hornerRow, h σ, pOffDiag_encode hN (fun t ↦ R.getD t 0) σ, h _,
    Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul, mul_ite, mul_one,
    mul_zero, Pmat_mul_apply, add_mul, Finset.sum_add_distrib, Finset.mul_sum, Finset.sum_mul,
    ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  rw [pow_mul, add_assoc]
  congr 1
  congr 1
  · refine Finset.sum_congr rfl fun τ _ ↦ by ring
  · have hswap1 : (∑ j : Fin N, if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 then
        ∑ τ : Cfg3 N, bondW w0 w1 j * (A (raisePair j (finRotate N j) σ) τ * (2 ^ W) ^ encode3 τ)
        else 0) =
      ∑ τ : Cfg3 N, ∑ j : Fin N,
        if (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2 then
          bondW w0 w1 j * A (raisePair j (finRotate N j) σ) τ * (2 ^ W) ^ encode3 τ else 0 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      by_cases h1 : (σ j).val < 2 ∧ (σ (finRotate N j)).val < 2
      · simp only [h1, and_self, ite_true]
        refine Finset.sum_congr rfl fun τ _ ↦ by ring
      · simp only [h1, ite_false, Finset.sum_const_zero]
    have hswap2 : (∑ j : Fin N, if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val then
        ∑ τ : Cfg3 N, bondW w0 w1 j * (A (lowerPair j (finRotate N j) σ) τ * (2 ^ W) ^ encode3 τ)
        else 0) =
      ∑ τ : Cfg3 N, ∑ j : Fin N,
        if 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val then
          bondW w0 w1 j * A (lowerPair j (finRotate N j) σ) τ * (2 ^ W) ^ encode3 τ else 0 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      by_cases h2 : 0 < (σ j).val ∧ 0 < (σ (finRotate N j)).val
      · simp only [h2, and_self, ite_true]
        refine Finset.sum_congr rfl fun τ _ ↦ by ring
      · simp only [h2, ite_false, Finset.sum_const_zero]
    rw [hswap1, hswap2, ← Finset.sum_add_distrib]

theorem traceCheck_spec {w0 w1 L W τ : ℕ} (hL : 1 ≤ L) {es cs : List ℕ}
    (hc : traceCheck w0 w1 (2 * L) (3 * L * (w0 + w1)) W τ es cs = true) :
    trace (ev (Pmat w0 w1 (2 * L)) cs ^ 2 ^ (es.length + 1)) ≤ τ := by
  have hN : 2 ≤ 2 * L := by omega
  set p0 := 3 * L * (w0 + w1)
  suffices H : ∀ (cs : List ℕ) (K : List ℕ → ℕ → Bool),
      (cs.foldr (fun c (acc : (List ℕ → ℕ → Bool) → Bool) K ↦ acc fun R b ↦
        mapSeq (hornerRow w0 w1 (2 * L) W c R) (List.range (3 ^ (2 * L))) fun R' ↦
          seq (c + p0 * b) fun b' ↦ K R' b')
        (fun K ↦ K ((List.range (3 ^ (2 * L))).map fun _ ↦ 0) 0)) K = true →
      ∃ R b, Rep (2 ^ W) R (ev (Pmat w0 w1 (2 * L)) cs) ∧ R.length = 3 ^ (2 * L) ∧
        RowLe (ev (Pmat w0 w1 (2 * L)) cs) b ∧ K R b = true by
    obtain ⟨R, b, h1, h2, h3, h4⟩ := H cs _ hc
    simpa using trace_pow_le es h1 h2 h3 h4
  intro cs
  induction cs with
  | nil =>
    intro K hK
    refine ⟨_, _, fun σ ↦ ?_, by simp, fun σ ↦ by simp [ev], hK⟩
    rw [getD_of_lt (by simpa using encode3_lt σ)]
    simp [ev]
  | cons c cs ih =>
    intro K hK
    obtain ⟨R, b, h1, -, h3, h4⟩ := ih _ hK
    simp only [mapSeq_eq, seq_eq] at h4
    have e : ev (Pmat w0 w1 (2 * L)) (c :: cs) =
        c • 1 + Pmat w0 w1 (2 * L) * ev (Pmat w0 w1 (2 * L)) cs := by
      simp [ev, nsmul_eq_mul]
    refine ⟨_, _, e ▸ rep_horner hN h1, by simp, ?_, h4⟩
    rw [e]
    intro σ
    have hmul : ∑ τ, (Pmat w0 w1 (2 * L) * ev (Pmat w0 w1 (2 * L)) cs) σ τ ≤ p0 * b :=
      (rowLe_Pmat w0 w1 L).mul h3 σ
    simp only [Matrix.add_apply, Finset.sum_add_distrib, Matrix.smul_apply, Matrix.one_apply,
      smul_eq_mul, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    exact Nat.add_le_add_left hmul c

/-! ### Spin-1 rotated `S^z` basis equivalence -/

open SpinOne SpinOneHeisenberg

/-- The `π`-rotation about `y` in the Cartesian basis: `diag(-1, 1, -1)`. -/
def rotYMat : Matrix (Fin 3) (Fin 3) ℂ := diagonal (fun i ↦ (rotY i : ℂ))

theorem rotYMat_conjTranspose : rotYMatᴴ = rotYMat := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [rotYMat, rotY]

theorem rotYMat_mul_self : rotYMat * rotYMat = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [rotYMat, rotY]

theorem rotYMat_conj_S (α : Fin 3) : rotYMatᴴ * S α * rotYMat = (rotY α : ℂ) • S α := by
  rw [rotYMat_conjTranspose, S_eq]
  fin_cases α <;>
    (ext i j; fin_cases i <;> fin_cases j <;> simp [rotYMat, rotY])

/-- Even-site unitary `U0 = szBasis` (Cartesian to `S^z`). -/
noncomputable abbrev U0 : Matrix (Fin 3) (Fin 3) ℂ := szBasis

/-- Odd-site unitary `U1 = rotYMat * szBasis` (`π`-rotation about `y`, then Cartesian to `S^z`). -/
noncomputable def U1 : Matrix (Fin 3) (Fin 3) ℂ := rotYMat * szBasis

theorem U0_unitary : U0ᴴ * U0 = 1 := szBasis_conjTranspose_mul_self

theorem U1_unitary : U1ᴴ * U1 = 1 := by
  rw [U1, conjTranspose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc rotYMatᴴ,
    rotYMat_conjTranspose, rotYMat_mul_self, Matrix.one_mul, szBasis_conjTranspose_mul_self]

theorem U1_conj_S (α : Fin 3) : U1ᴴ * S α * U1 = (rotY α : ℂ) • spinZ α := by
  calc U1ᴴ * S α * U1
      = szBasisᴴ * (rotYMatᴴ * S α * rotYMat) * szBasis := by
        simp only [U1, conjTranspose_mul, Matrix.mul_assoc]
    _ = szBasisᴴ * ((rotY α : ℂ) • S α) * szBasis := by rw [rotYMat_conj_S]
    _ = (rotY α : ℂ) • (szBasisᴴ * S α * szBasis) := by rw [Matrix.mul_smul, Matrix.smul_mul]
    _ = (rotY α : ℂ) • spinZ α := by rw [conj_S]

/-- The rotated integer exchange `-S^z ⊗ S^z - (S^+ ⊗ S^+ + S^- ⊗ S^-)/2` in the `S^z` basis. -/
def stoqExchangeZ : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℤ := fun p q ↦
  (if p = q then -(mz p.1 * mz p.2) else 0) -
    (if q.1.val = p.1.val + 1 ∧ q.2.val = p.2.val + 1 then 1 else 0) -
    (if p.1.val = q.1.val + 1 ∧ p.2.val = q.2.val + 1 then 1 else 0)

theorem stoqExchangeZ_isHermitian : (stoqExchangeZ.map (↑) : Matrix _ _ ℂ).IsHermitian := by
  ext ⟨a, b⟩ ⟨c, d⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
    simp [stoqExchangeZ, mz]

theorem sum_rotY_spinZ_kronecker :
    ∑ α, (rotY α : ℂ) • (spinZ α ⊗ₖ spinZ α) = stoqExchangeZ.map (↑) := by
  ext ⟨a, b⟩ ⟨c, d⟩
  simp only [Fin.sum_univ_three, Matrix.add_apply, Matrix.smul_apply, kroneckerMap_apply,
    map_apply, smul_eq_mul]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
    simp [spinZ, rotY, stoqExchangeZ, mz] <;> ring_nf <;> simp [invSqrtTwo_sq] <;> norm_num

theorem conj_exchange_01 :
    (U0 ⊗ₖ U1)ᴴ * SpinOne.exchange * (U0 ⊗ₖ U1) = stoqExchangeZ.map (↑) := by
  rw [SpinOne.exchange, Finset.mul_sum, Finset.sum_mul, ← sum_rotY_spinZ_kronecker]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  rw [conjTranspose_kronecker, ← mul_kronecker_mul, ← mul_kronecker_mul, conj_S, U1_conj_S,
    kronecker_smul]

theorem conj_exchange_10 :
    (U1 ⊗ₖ U0)ᴴ * SpinOne.exchange * (U1 ⊗ₖ U0) = stoqExchangeZ.map (↑) := by
  rw [SpinOne.exchange, Finset.mul_sum, Finset.sum_mul, ← sum_rotY_spinZ_kronecker]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  rw [conjTranspose_kronecker, ← mul_kronecker_mul, ← mul_kronecker_mul, conj_S, U1_conj_S,
    smul_kronecker]

/-- Cell unitary `U0 ⊗ U1` on `Fin 3 × Fin 3`. -/
noncomputable def cellU : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ := U0 ⊗ₖ U1

theorem cellU_unitary : cellUᴴ * cellU = 1 := by
  rw [cellU, conjTranspose_kronecker, ← mul_kronecker_mul, U0_unitary, U1_unitary,
    one_kronecker_one]

/-- The rotated stoquastic Hamiltonian on `2L` spin-1 sites (`Fin (2 * L) → Fin 3`). -/
noncomputable def stoqHam (q w0 w1 L : ℕ) : Matrix (Cfg3 (2 * L)) (Cfg3 (2 * L)) ℂ :=
  ((q : ℂ)⁻¹) • ∑ j : Fin (2 * L),
    (bondW w0 w1 j : ℂ) • bondOp j (finRotate (2 * L) j) (stoqExchangeZ.map (↑))

theorem stoqHam_isHermitian (q w0 w1 L : ℕ) : (stoqHam q w0 w1 L).IsHermitian := by
  change (stoqHam q w0 w1 L)ᴴ = stoqHam q w0 w1 L
  simp only [stoqHam, conjTranspose_smul, conjTranspose_sum, bondOp_conjTranspose,
    stoqExchangeZ_isHermitian.eq, star_inv₀, Complex.star_def, Complex.conj_natCast]

/-- Flattening `L` two-spin cells `Fin L → Fin 3 × Fin 3` into `2L` spin-1 sites `Cfg3 (2 * L)`. -/
def cellEquiv (L : ℕ) : (Fin L → Fin 3 × Fin 3) ≃ Cfg3 (2 * L) where
  toFun σ k := if k.val % 2 = 0 then (σ ⟨k.val / 2, by omega⟩).1 else (σ ⟨k.val / 2, by omega⟩).2
  invFun τ j := (τ ⟨2 * j.val, by omega⟩, τ ⟨2 * j.val + 1, by omega⟩)
  left_inv σ := by
    ext j
    · simp only [Nat.mul_mod_right, ite_true]
      exact congrArg (fun idx ↦ (σ idx).1.val) (Fin.ext (by dsimp; omega))
    · have hm : (2 * j.val + 1) % 2 ≠ 0 := by omega
      simp only [hm, ite_false]
      exact congrArg (fun idx ↦ (σ idx).2.val) (Fin.ext (by dsimp; omega))
  right_inv τ := by
    ext k
    dsimp only
    split_ifs with h
    · exact congrArg (fun idx ↦ (τ idx).val) (Fin.ext (by dsimp; omega))
    · exact congrArg (fun idx ↦ (τ idx).val) (Fin.ext (by dsimp; omega))

/-- Conjugation of `SpinOneDimerized.model (9 / 10)` to `stoqHam 10 1 19 L`. -/
theorem dimerized_bondMatrix_eq {δ : ℝ} (hδ : 0 ≤ 1 + δ) :
    (CertifiedGaps.SpinOneDimerized.model δ).bondMatrix =
      ((1 + δ : ℝ) : ℂ) • ∑ α, ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ S α) ⊗ₖ
        (S α ⊗ₖ (1 : Matrix (Fin 3) (Fin 3) ℂ)) := by
  rw [RPRing.bondMatrix]
  have hCc : ∀ α, (CertifiedGaps.SpinOneDimerized.model δ).Cc α =
      ((Real.sqrt (1 + δ) : ℝ) : ℂ) • ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ (G α).map (↑)) := by
    intro α
    ext ⟨a, b⟩ ⟨c, d⟩
    simp only [RPRing.Cc, CertifiedGaps.SpinOneDimerized.model, Matrix.map_apply,
      Matrix.smul_apply, kroneckerMap_apply, one_apply, smul_eq_mul]
    by_cases h : a = c <;> simp [h]
  have hDc : ∀ α, (CertifiedGaps.SpinOneDimerized.model δ).Dc α =
      ((Real.sqrt (1 + δ) : ℝ) : ℂ) • ((G α).map (↑) ⊗ₖ (1 : Matrix (Fin 3) (Fin 3) ℂ)) := by
    intro α
    rw [RPRing.Dc, hCc α, Matrix.mul_smul, Matrix.smul_mul]
    congr 1
    ext ⟨a, b⟩ ⟨c, d⟩
    let F : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ := cellSwap.map Complex.ofReal
    have hmul : ∀ X : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ,
        (F * X * F) (a, b) (c, d) = X (b, a) (d, c) := by
      intro X
      fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
        simp [F, cellSwap, Matrix.mul_apply, Fintype.sum_prod_type, Fin.sum_univ_three]
    change (F * ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ (G α).map Complex.ofReal) * F) (a, b) (c, d) = _
    rw [hmul]
    simp [kroneckerMap_apply, one_apply, mul_comm]
  have hsq : ((Real.sqrt (1 + δ) : ℝ) : ℂ) * ((Real.sqrt (1 + δ) : ℝ) : ℂ) = ((1 + δ : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt hδ]
  ext ⟨⟨a, b⟩, ⟨c, d⟩⟩ ⟨⟨e, f⟩, ⟨g, h⟩⟩
  simp only [Matrix.neg_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul,
    hCc, hDc, kroneckerMap_apply]
  rw [← Finset.sum_neg_distrib, Finset.mul_sum]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  have hG := congrFun (congrFun (map_G_kronecker α) (b, c)) (f, g)
  simp only [Matrix.neg_apply, kroneckerMap_apply] at hG
  calc -((Real.sqrt (1 + δ) : ℂ) * ((1 : Matrix (Fin 3) (Fin 3) ℂ) a e * (G α).map (↑) b f) *
        ((Real.sqrt (1 + δ) : ℂ) * ((G α).map (↑) c g * (1 : Matrix (Fin 3) (Fin 3) ℂ) d h)))
      = -(((Real.sqrt (1 + δ) : ℂ) * (Real.sqrt (1 + δ) : ℂ)) *
          ((1 : Matrix (Fin 3) (Fin 3) ℂ) a e * (1 : Matrix (Fin 3) (Fin 3) ℂ) d h) *
          ((G α).map (↑) b f * (G α).map (↑) c g)) := by ring
    _ = -(((1 + δ : ℝ) : ℂ) *
          ((1 : Matrix (Fin 3) (Fin 3) ℂ) a e * (1 : Matrix (Fin 3) (Fin 3) ℂ) d h) *
          -(S α b f * S α c g)) := by rw [hsq, hG]
    _ = ((1 + δ : ℝ) : ℂ) *
          ((1 : Matrix (Fin 3) (Fin 3) ℂ) a e * S α b f *
            (S α c g * (1 : Matrix (Fin 3) (Fin 3) ℂ) d h)) := by ring

theorem dimerized_oc_eq (δ : ℝ) :
    (CertifiedGaps.SpinOneDimerized.model δ).oc = ((1 - δ : ℝ) : ℂ) • SpinOne.exchange := by
  ext ⟨a, b⟩ ⟨c, d⟩
  simp only [RPRing.oc, CertifiedGaps.SpinOneDimerized.model, Matrix.map_apply,
    Matrix.smul_apply, Matrix.sum_apply, SpinOne.exchange,
    kroneckerMap_apply, smul_eq_mul, Complex.ofReal_mul, Complex.ofReal_neg,
    Complex.ofReal_sum, Complex.ofReal_sub, Complex.ofReal_one]
  rw [neg_mul, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  have hG := congrFun (congrFun (map_G_kronecker α) (a, b)) (c, d)
  simp only [Matrix.neg_apply, kroneckerMap_apply, Matrix.map_apply] at hG
  rw [hG]; ring

theorem gibbsTrace_reindex {α β : Type*} [Fintype α] [Fintype β] [DecidableEq α] [DecidableEq β]
    (e : α ≃ β) (H : Matrix α α ℂ) (t : ℝ) :
    gibbsTrace (Matrix.reindex e e H) t = gibbsTrace H t := by
  let f : Matrix α α ℂ ≃ₐ[ℂ] Matrix β β ℂ := Matrix.reindexAlgEquiv ℂ ℂ e
  have hf : Continuous f := by
    refine continuous_pi fun i ↦ continuous_pi fun j ↦ ?_
    exact (continuous_apply (e.symm j)).comp (continuous_apply (e.symm i))
  have hfinv : Continuous f.symm := by
    refine continuous_pi fun i ↦ continuous_pi fun j ↦ ?_
    exact (continuous_apply (e j)).comp (continuous_apply (e i))
  have hE : NormedSpace.exp ((-(t : ℂ)) • Matrix.reindex e e H) =
      Matrix.reindex e e (NormedSpace.exp ((-(t : ℂ)) • H)) := by
    have htsum : f (∑' n : ℕ, ((n.factorial : ℚ)⁻¹ • ((-(t : ℂ)) • H) ^ n)) =
        ∑' n : ℕ, f ((n.factorial : ℚ)⁻¹ • ((-(t : ℂ)) • H) ^ n) :=
      Function.LeftInverse.map_tsum (g := f.toAddMonoidHom) _ hf hfinv f.left_inv
    change NormedSpace.exp ((-(t : ℂ)) • Matrix.reindex e e H) =
      f (NormedSpace.exp ((-(t : ℂ)) • H))
    rw [NormedSpace.exp_eq_tsum_rat, NormedSpace.exp_eq_tsum_rat]
    dsimp only
    rw [htsum]
    congr 1
    funext n
    have hsm : f ((-(t : ℂ)) • H) = (-(t : ℂ)) • Matrix.reindex e e H := by
      rw [map_smul]; rfl
    rw [← hsm, ← map_pow]
    ext i j
    simp [f, Matrix.reindex_apply, Matrix.submatrix_apply]
  rw [gibbsTrace, gibbsTrace, hE]
  congr 1
  simp only [Matrix.trace, Matrix.diag, Matrix.reindex_apply, Matrix.submatrix_apply]
  exact Equiv.sum_comp e.symm (fun a ↦ NormedSpace.exp ((-(t : ℂ)) • H) a a)

/-- Indexing equivalence splitting `Fin (2 * L)` into `(cell, even/odd)` pairs. -/
def idxEquiv (L : ℕ) : Fin L × Fin 2 ≃ Fin (2 * L) where
  toFun p := ⟨2 * p.1.val + p.2.val, by omega⟩
  invFun k := (⟨k.val / 2, by omega⟩, ⟨k.val % 2, by omega⟩)
  left_inv p := by
    ext <;> dsimp
    · have := p.2.isLt; omega
    · have := p.2.isLt; omega
  right_inv k := by ext; dsimp; omega

/-- Unitary equivalence between `SpinOneDimerized.model (9 / 10)` and `stoqHam 10 1 19 L`. -/
theorem partitionFunction_eq_gibbsTrace {L : ℕ} (hL : 2 ≤ L) (β : ℝ) :
    (CertifiedGaps.SpinOneDimerized.model (9 / 10)).partitionFunction L β =
      gibbsTrace (stoqHam 10 1 19 L) β := by
  set M := CertifiedGaps.SpinOneDimerized.model (9 / 10 : ℝ)
  set V := piTensor (fun _ : Fin L ↦ cellU)
  have hV : Vᴴ * V = 1 := piTensor_const_conjTranspose_mul_self cellU cellU_unitary
  change gibbsTrace (M.hamiltonian L) β = gibbsTrace (stoqHam 10 1 19 L) β
  rw [← gibbsTrace_conj V (M.hamiltonian L) hV, ← gibbsTrace_reindex (cellEquiv L) _ β]
  congr 1
  have hconj : Vᴴ * M.hamiltonian L * V =
      ((19 / 10 : ℝ) : ℂ) • ∑ j : Fin L, bondOp j (finRotate L j)
        (Matrix.of fun p q : (Fin 3 × Fin 3) × (Fin 3 × Fin 3) ↦
          if p.1.1 = q.1.1 ∧ p.2.2 = q.2.2 then
            (stoqExchangeZ (p.1.2, p.2.1) (q.1.2, q.2.1) : ℂ) else 0) +
      ((1 / 10 : ℝ) : ℂ) • ∑ j : Fin L, siteOp j (stoqExchangeZ.map (↑)) := by
    rw [RPRing.hamiltonian, Matrix.mul_add, Matrix.add_mul, Finset.mul_sum, Finset.sum_mul,
      Finset.mul_sum, Finset.sum_mul]
    congr 1
    · rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      rw [RPRing.bond, conj_bondOp_const cellU cellU_unitary (ne_finRotate hL j),
        dimerized_bondMatrix_eq (by norm_num), Matrix.mul_smul, Matrix.smul_mul, bondOp_smul]
      have h19 : ((1 + (9 / 10 : ℝ) : ℝ) : ℂ) = ((19 / 10 : ℝ) : ℂ) := by norm_num
      rw [h19]
      congr 2
      rw [Finset.mul_sum, Finset.sum_mul]
      have hterm : ∀ α : Fin 3,
          (cellU ⊗ₖ cellU)ᴴ * (((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ S α) ⊗ₖ
            (S α ⊗ₖ (1 : Matrix (Fin 3) (Fin 3) ℂ))) * (cellU ⊗ₖ cellU) =
            (1 ⊗ₖ ((rotY α : ℂ) • spinZ α)) ⊗ₖ (spinZ α ⊗ₖ 1) := by
        intro α
        rw [cellU, conjTranspose_kronecker, conjTranspose_kronecker,
          ← mul_kronecker_mul, ← mul_kronecker_mul,
          ← mul_kronecker_mul, ← mul_kronecker_mul,
          ← mul_kronecker_mul, ← mul_kronecker_mul,
          Matrix.mul_one, Matrix.mul_one, U0_unitary, U1_unitary, U1_conj_S, conj_S]
      simp_rw [hterm]
      ext ⟨⟨a, b⟩, ⟨c, d⟩⟩ ⟨⟨e, f⟩, ⟨g, h⟩⟩
      simp only [Matrix.sum_apply, kroneckerMap_apply, Matrix.smul_apply, smul_eq_mul,
        one_apply, of_apply]
      by_cases h1 : a = e ∧ d = h
      · rcases h1 with ⟨rfl, rfl⟩
        simp only [ite_true, one_mul, mul_one, and_self]
        have := congrFun (congrFun sum_rotY_spinZ_kronecker (b, c)) (f, g)
        simp only [Matrix.sum_apply, Matrix.smul_apply, kroneckerMap_apply, map_apply,
          smul_eq_mul] at this
        simpa [mul_assoc] using this
      · simp only [h1, ite_false]
        refine Finset.sum_eq_zero fun α _ ↦ ?_
        rcases not_and_or.mp h1 with hne | hne <;> simp [hne]
    · rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      rw [RPRing.site]
      have hs : Vᴴ * siteOp j M.oc * V = siteOp j (cellUᴴ * M.oc * cellU) := by
        have h := conj_siteOp (fun _ : Fin L ↦ cellUᴴ)
          (fun _ ↦ by rw [conjTranspose_conjTranspose, cellU_unitary]) j M.oc
        simpa [V, conjTranspose_piTensor] using h
      have hsite_smul : ∀ (c : ℂ) (A : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ),
          siteOp j (c • A) = c • siteOp j A := by
        intro c A; ext σ τ
        simp only [siteOp_apply, Matrix.smul_apply, smul_eq_mul]; split_ifs <;> simp
      rw [hs, dimerized_oc_eq, Matrix.mul_smul, Matrix.smul_mul, cellU, conj_exchange_01,
        hsite_smul]
      have h1 : ((1 - (9 / 10 : ℝ) : ℝ) : ℂ) = ((1 / 10 : ℝ) : ℂ) := by norm_num
      rw [h1]
  rw [hconj]
  ext σ τ
  simp only [Matrix.reindex_apply, Matrix.submatrix_apply, Matrix.add_apply, Matrix.smul_apply,
    Matrix.sum_apply, smul_eq_mul, stoqHam]
  rw [← Equiv.sum_comp (idxEquiv L), Fintype.sum_prod_type]
  simp only [Fin.sum_univ_two, idxEquiv, Equiv.coe_fn_mk, Fin.val_zero, Fin.val_one, add_zero]
  have hev : ∀ j : Fin L, bondW 1 19 (2 * j.val) = 1 := fun j ↦ by simp [bondW]
  have hod : ∀ j : Fin L, bondW 1 19 (2 * j.val + 1) = 19 := fun j ↦ by
    have hm : (2 * j.val + 1) % 2 = 1 := by omega
    simp [bondW, hm]
  simp_rw [hev, hod, Finset.sum_add_distrib, ← Finset.mul_sum]
  have h10 : ((10 : ℕ) : ℂ)⁻¹ = ((1 / 10 : ℝ) : ℂ) := by push_cast; norm_num
  have h19 : ((10 : ℕ) : ℂ)⁻¹ * (19 : ℕ) = ((19 / 10 : ℝ) : ℂ) := by push_cast; norm_num
  rw [mul_add, ← mul_assoc, ← mul_assoc, h19, h10, Nat.cast_one, mul_one]
  rw [add_comm (((1 / 10 : ℝ) : ℂ) * _)]
  congr 1
  · congr 1
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    have hrot : finRotate (2 * L) ⟨2 * j.val + 1, by omega⟩ =
        ⟨2 * (finRotate L j).val, by omega⟩ := by
      apply Fin.ext
      dsimp only
      rw [val_finRotate, val_finRotate]
      dsimp only
      split_ifs <;> omega
    rw [hrot]
    simp only [bondOp, of_apply, map_apply]
    have hcond : ((∀ i : Fin L, i ≠ j → i ≠ finRotate L j →
        (cellEquiv L).symm σ i = (cellEquiv L).symm τ i) ∧
        ((cellEquiv L).symm σ j).1 = ((cellEquiv L).symm τ j).1 ∧
        ((cellEquiv L).symm σ (finRotate L j)).2 =
          ((cellEquiv L).symm τ (finRotate L j)).2) ↔
        (∀ k : Fin (2 * L), k ≠ ⟨2 * j.val + 1, by omega⟩ →
          k ≠ ⟨2 * (finRotate L j).val, by omega⟩ → σ k = τ k) := by
      simp only [cellEquiv, Equiv.coe_fn_symm_mk]
      constructor
      · rintro ⟨hall, hleft, hright⟩ k hk1 hk2
        set i : Fin L := ⟨k.val / 2, by omega⟩
        by_cases hij : i = j
        · have hk_even : k.val = 2 * j.val := by
            have := congrArg Fin.val hij; dsimp [i] at this
            have : k.val ≠ 2 * j.val + 1 := fun h ↦ hk1 (Fin.ext h)
            omega
          convert hleft using 2 <;> exact Fin.ext hk_even
        · by_cases hir : i = finRotate L j
          · have hk_odd : k.val = 2 * (finRotate L j).val + 1 := by
              have := congrArg Fin.val hir; dsimp [i] at this
              have : k.val ≠ 2 * (finRotate L j).val := fun h ↦ hk2 (Fin.ext h)
              omega
            convert hright using 2 <;> exact Fin.ext hk_odd
          · have hi := hall i hij hir
            rw [Prod.mk.injEq] at hi
            by_cases hmod : k.val % 2 = 0
            · have : k = ⟨2 * i.val, by omega⟩ := Fin.ext (by dsimp [i]; omega)
              rw [this]; exact hi.1
            · have : k = ⟨2 * i.val + 1, by omega⟩ := Fin.ext (by dsimp [i]; omega)
              rw [this]; exact hi.2
      · intro h
        refine ⟨fun i hij hir ↦ Prod.ext ?_ ?_, ?_, ?_⟩
        · exact h ⟨2 * i.val, by omega⟩
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
            (fun heq ↦ hir (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
        · exact h ⟨2 * i.val + 1, by omega⟩
            (fun heq ↦ hij (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
        · exact h ⟨2 * j.val, by omega⟩
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
            (fun heq ↦ ne_finRotate hL j
              (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
        · exact h ⟨2 * (finRotate L j).val + 1, by omega⟩
            (fun heq ↦ (ne_finRotate hL j).symm
              (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
    rw [← ite_and]
    exact if_congr hcond (by simp [cellEquiv]) rfl
  · congr 1
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    have hrot : finRotate (2 * L) ⟨2 * j.val, by omega⟩ = ⟨2 * j.val + 1, by omega⟩ := by
      apply Fin.ext; dsimp only; rw [val_finRotate]; dsimp only; split_ifs <;> omega
    rw [hrot, siteOp_apply]
    simp only [bondOp, of_apply, map_apply]
    have hcond : (∀ i : Fin L, i ≠ j → (cellEquiv L).symm σ i = (cellEquiv L).symm τ i) ↔
        (∀ k : Fin (2 * L), k ≠ ⟨2 * j.val, by omega⟩ →
          k ≠ ⟨2 * j.val + 1, by omega⟩ → σ k = τ k) := by
      simp only [cellEquiv, Equiv.coe_fn_symm_mk]
      constructor
      · intro hall k hk1 hk2
        set i : Fin L := ⟨k.val / 2, by omega⟩
        have hij : i ≠ j := by
          intro h
          have hv := congrArg Fin.val h; dsimp [i] at hv
          have h1 : k.val ≠ 2 * j.val := fun heq ↦ hk1 (Fin.ext heq)
          have h2 : k.val ≠ 2 * j.val + 1 := fun heq ↦ hk2 (Fin.ext heq)
          omega
        have hi := hall i hij
        rw [Prod.mk.injEq] at hi
        by_cases hmod : k.val % 2 = 0
        · have : k = ⟨2 * i.val, by omega⟩ := Fin.ext (by dsimp [i]; omega)
          rw [this]; exact hi.1
        · have : k = ⟨2 * i.val + 1, by omega⟩ := Fin.ext (by dsimp [i]; omega)
          rw [this]; exact hi.2
      · intro h i hij
        refine Prod.ext ?_ ?_
        · exact h ⟨2 * i.val, by omega⟩
            (fun heq ↦ hij (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
        · exact h ⟨2 * i.val + 1, by omega⟩
            (fun heq ↦ by have hv := congrArg Fin.val heq; dsimp only at hv; omega)
            (fun heq ↦ hij (Fin.ext (by have hv := congrArg Fin.val heq; dsimp only at hv; omega)))
    exact if_congr hcond (by simp [cellEquiv]) rfl

/-! ### Exact identity `Pmat = L(w0 + w1) I - q H_stoq` and spectrum bound -/

theorem raisePair_val_fst {N : ℕ} {j k : Fin N} (hjk : j ≠ k) (σ : Cfg3 N) :
    (raisePair j k σ j).val = min 2 ((σ j).val + 1) := by
  simp [raisePair, raiseAt, Function.update_of_ne hjk]

theorem raisePair_val_snd {N : ℕ} {j k : Fin N} (hjk : j ≠ k) (σ : Cfg3 N) :
    (raisePair j k σ k).val = min 2 ((σ k).val + 1) := by
  simp [raisePair, raiseAt, Function.update_of_ne hjk.symm]

theorem raisePair_apply_ne {N : ℕ} {j k i : Fin N} (hij : i ≠ j) (hik : i ≠ k) (σ : Cfg3 N) :
    raisePair j k σ i = σ i := by
  simp [raisePair, raiseAt, Function.update_of_ne hik, Function.update_of_ne hij]

theorem lowerPair_val_fst {N : ℕ} {j k : Fin N} (hjk : j ≠ k) (σ : Cfg3 N) :
    (lowerPair j k σ j).val = (σ j).val - 1 := by
  simp [lowerPair, lowerAt, Function.update_of_ne hjk]

theorem lowerPair_val_snd {N : ℕ} {j k : Fin N} (hjk : j ≠ k) (σ : Cfg3 N) :
    (lowerPair j k σ k).val = (σ k).val - 1 := by
  simp [lowerPair, lowerAt, Function.update_of_ne hjk.symm]

theorem lowerPair_apply_ne {N : ℕ} {j k i : Fin N} (hij : i ≠ j) (hik : i ≠ k) (σ : Cfg3 N) :
    lowerPair j k σ i = σ i := by
  simp [lowerPair, lowerAt, Function.update_of_ne hik, Function.update_of_ne hij]

theorem Pmat_symm {w0 w1 N : ℕ} (hN : 2 ≤ N) (σ τ : Cfg3 N) :
    Pmat w0 w1 N σ τ = Pmat w0 w1 N τ σ := by
  simp only [Pmat]
  have hd : (if τ = σ then pdiag w0 w1 N (encode3 σ) else 0) =
      (if σ = τ then pdiag w0 w1 N (encode3 τ) else 0) := by
    by_cases h : τ = σ
    · subst h; simp
    · simp [h, Ne.symm h]
  rw [hd, add_assoc, add_assoc]
  congr 1
  rw [add_comm (∑ j : Fin N, if (τ j).val < 2 ∧ _ then _ else _)]
  have hpair : ∀ (σ' τ' : Cfg3 N) (j : Fin N),
      ((σ' j).val < 2 ∧ (σ' (finRotate N j)).val < 2 ∧ τ' = raisePair j (finRotate N j) σ') ↔
      (0 < (τ' j).val ∧ 0 < (τ' (finRotate N j)).val ∧ σ' = lowerPair j (finRotate N j) τ') := by
    intro σ' τ' j
    have hne : j ≠ finRotate N j := ne_finRotate hN j
    constructor
    · rintro ⟨h1, h2, rfl⟩
      have hv1 := raisePair_val_fst hne σ'
      have hv2 := raisePair_val_snd hne σ'
      refine ⟨by omega, by omega, ?_⟩
      ext i
      by_cases hi1 : i = finRotate N j
      · subst hi1; rw [lowerPair_val_snd hne, hv2]; omega
      · by_cases hi2 : i = j
        · subst hi2; rw [lowerPair_val_fst hne, hv1]; omega
        · rw [lowerPair_apply_ne hi2 hi1, raisePair_apply_ne hi2 hi1]
    · rintro ⟨h1, h2, rfl⟩
      have hv1 := lowerPair_val_fst hne τ'
      have hv2 := lowerPair_val_snd hne τ'
      have hlt1 : (τ' j).val < 3 := (τ' j).2
      have hlt2 : (τ' (finRotate N j)).val < 3 := (τ' (finRotate N j)).2
      refine ⟨by omega, by omega, ?_⟩
      ext i
      by_cases hi1 : i = finRotate N j
      · subst hi1; rw [raisePair_val_snd hne, hv2]; omega
      · by_cases hi2 : i = j
        · subst hi2; rw [raisePair_val_fst hne, hv1]; omega
        · rw [raisePair_apply_ne hi2 hi1, lowerPair_apply_ne hi2 hi1]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ if_congr (hpair σ τ j) rfl rfl
  · refine Finset.sum_congr rfl fun j _ ↦ if_congr (hpair τ σ j).symm rfl rfl

theorem Pmat_eq_shift_sub {q w0 w1 L : ℕ} (hq : 0 < q) (hL : 1 ≤ L) :
    (Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) =
      ((L * (w0 + w1) : ℕ) : ℂ) • (1 : Matrix (Cfg3 (2 * L)) (Cfg3 (2 * L)) ℂ) -
        (q : ℂ) • stoqHam q w0 w1 L := by
  have hN : 2 ≤ 2 * L := by omega
  have hq' : (q : ℂ) ≠ 0 := by exact_mod_cast hq.ne'
  rw [stoqHam, smul_smul, mul_inv_cancel₀ hq', one_smul]
  ext σ τ
  simp only [Matrix.map_apply, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply,
    Matrix.sum_apply, smul_eq_mul, Pmat, Nat.cast_add, Nat.cast_sum]
  rw [← sum_bondW_even w0 w1 L, Nat.cast_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
  have hdiag : ((if τ = σ then pdiag w0 w1 (2 * L) (encode3 σ) else 0 : ℕ) : ℂ) =
      ∑ j : Fin (2 * L), (if τ = σ then
        (bondW w0 w1 j : ℂ) * (diagPair (σ j).val (σ (finRotate (2 * L) j)).val : ℂ) else 0) := by
    by_cases h : τ = σ
    · subst h; rw [pdiag_encode]; simp only [ite_true, Nat.cast_sum, Nat.cast_mul]
    · simp only [h, ite_false, Nat.cast_zero, Finset.sum_const_zero]
  rw [hdiag, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ ↦ ?_
  set k := finRotate (2 * L) j
  simp only [bondOp, of_apply, Matrix.map_apply]
  have hne : j ≠ k := ne_finRotate hN j
  by_cases hoff : ∀ i : Fin (2 * L), i ≠ j → i ≠ k → σ i = τ i
  · rw [ite_eq_left_iff.mpr fun h ↦ (h hoff).elim]
    have h1 : (τ = σ) ↔ (σ j = τ j ∧ σ k = τ k) := by
      constructor
      · rintro rfl; exact ⟨rfl, rfl⟩
      · rintro ⟨h1, h2⟩; funext i
        by_cases hij : i = j
        · subst hij; exact h1.symm
        · by_cases hik : i = k
          · subst hik; exact h2.symm
          · exact (hoff i hij hik).symm
    have h2 : ((σ j).val < 2 ∧ (σ k).val < 2 ∧ τ = raisePair j k σ) ↔
        ((τ j).val = (σ j).val + 1 ∧ (τ k).val = (σ k).val + 1) := by
      constructor
      · rintro ⟨hj, hk, rfl⟩
        rw [raisePair_val_fst hne, raisePair_val_snd hne]; omega
      · rintro ⟨hj, hk⟩
        have hlt1 : (σ j).val < 2 := by have := (τ j).2; omega
        have hlt2 : (σ k).val < 2 := by have := (τ k).2; omega
        refine ⟨hlt1, hlt2, ?_⟩
        ext i
        by_cases hik : i = k
        · subst hik; rw [raisePair_val_snd hne]; omega
        · by_cases hij : i = j
          · subst hij; rw [raisePair_val_fst hne]; omega
          · rw [raisePair_apply_ne hij hik]; exact congrArg Fin.val (hoff i hij hik).symm
    have h3 : (0 < (σ j).val ∧ 0 < (σ k).val ∧ τ = lowerPair j k σ) ↔
        ((σ j).val = (τ j).val + 1 ∧ (σ k).val = (τ k).val + 1) := by
      constructor
      · rintro ⟨hj, hk, rfl⟩
        rw [lowerPair_val_fst hne, lowerPair_val_snd hne]; omega
      · rintro ⟨hj, hk⟩
        refine ⟨by omega, by omega, ?_⟩
        ext i
        by_cases hik : i = k
        · subst hik; rw [lowerPair_val_snd hne]; omega
        · by_cases hij : i = j
          · subst hij; rw [lowerPair_val_fst hne]; omega
          · rw [lowerPair_apply_ne hij hik]; exact congrArg Fin.val (hoff i hij hik).symm
    have hEq : (σ = τ) ↔ (σ j = τ j ∧ σ k = τ k) := by rw [eq_comm, h1]
    rw [if_congr h1 rfl rfl, if_congr h2 rfl rfl, if_congr h3 rfl rfl, if_congr hEq rfl rfl]
    simp only [stoqExchangeZ, Prod.mk.injEq]
    generalize σ j = a; generalize σ k = b; generalize τ j = c; generalize τ k = d
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
      simp [diagPair, mz] <;> ring
  · have hns : τ ≠ σ := fun h ↦ hoff fun i _ _ ↦ by rw [h]
    have hnr : ¬ ((σ j).val < 2 ∧ (σ k).val < 2 ∧ τ = raisePair j k σ) := by
      rintro ⟨_, _, rfl⟩
      exact hoff fun i hij hik ↦ (raisePair_apply_ne hij hik σ).symm
    have hnl : ¬ (0 < (σ j).val ∧ 0 < (σ k).val ∧ τ = lowerPair j k σ) := by
      rintro ⟨_, _, rfl⟩
      exact hoff fun i hij hik ↦ (lowerPair_apply_ne hij hik σ).symm
    simp only [hoff, hns, Ne.symm hns, hnr, hnl, ite_false, Nat.cast_zero, add_zero, mul_zero,
      sub_zero]

theorem Pmat_cast {q w0 w1 L : ℕ} (hq : 0 < q) (hL : 1 ≤ L) :
    (Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) =
      (stoqHam_isHermitian q w0 w1 L).cfc (fun x ↦ L * (w0 + w1) - q * x) := by
  set hH := stoqHam_isHermitian q w0 w1 L
  have e1 := hermFun_smul hH ((L * (w0 + w1) : ℕ) : ℝ) (fun _ ↦ 1)
  have e2 := hermFun_smul hH (q : ℝ) id
  rw [hermFun_one] at e1
  rw [hermFun_id] at e2
  have e3 := hermFun_sub hH (fun _ ↦ ((L * (w0 + w1) : ℕ) : ℝ) * 1) (fun x ↦ (q : ℝ) * id x)
  rw [← e1, ← e2] at e3
  simp only [mul_one, id] at e3
  rw [Pmat_eq_shift_sub hq hL]
  have hfn : (fun x : ℝ ↦ ((L * (w0 + w1) : ℕ) : ℝ) - (q : ℝ) * x) =
      (fun x : ℝ ↦ (L : ℝ) * ((w0 : ℝ) + (w1 : ℝ)) - (q : ℝ) * x) := by
    ext x; push_cast; rfl
  rw [← hfn, ← e3]
  rfl

theorem ev_map {S T : Type*} [Semiring S] [Semiring T] (φ : S →+* T) (x : S) (cs : List ℕ) :
    φ (ev x cs) = ev (φ x) cs := by
  induction cs with
  | nil => simp [ev]
  | cons c cs ih => simp [ev, ih]

theorem trace_cfc {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) :
    trace (hA.cfc f) = ((∑ i, f (hA.eigenvalues i) : ℝ) : ℂ) := by
  rw [hermFun_eq, Matrix.trace_mul_comm, ← Matrix.mul_assoc, eigU_star_mul, Matrix.one_mul,
    trace_diagonal]
  push_cast
  rfl

theorem ev_cfc {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) (cs : List ℕ) :
    ev (hA.cfc f) cs = hA.cfc (fun x ↦ ev (f x) cs) := by
  induction cs with
  | nil => simp [ev, hermFun_eq]
  | cons c cs ih =>
    have h1 : ((c : ℕ) : Matrix n n ℂ) = hA.cfc (fun _ ↦ (c : ℝ)) := by
      have := hermFun_smul hA (c : ℝ) (fun _ ↦ 1)
      rw [hermFun_one] at this
      simp only [mul_one] at this
      rw [← this]
      ext i j
      simp [Matrix.natCast_apply, Matrix.one_apply]
    simp only [ev, ih, h1, hermFun_mul, hermFun_add]

theorem cfc_pow {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) (m : ℕ) : hA.cfc f ^ m = hA.cfc (fun x ↦ f x ^ m) := by
  induction m with
  | zero => simp only [pow_zero, hermFun_one]
  | succ m ih => rw [pow_succ, ih, hermFun_mul]; simp only [pow_succ]

theorem trace_ev {q w0 w1 L : ℕ} (hq : 0 < q) (hL : 1 ≤ L) (cs : List ℕ) (m : ℕ) :
    ((trace (ev (Pmat w0 w1 (2 * L)) cs ^ m) : ℕ) : ℝ) =
      ∑ i, ev (L * (w0 + w1) - q * (stoqHam_isHermitian q w0 w1 L).eigenvalues i : ℝ) cs ^ m := by
  set φ := (Nat.castRingHom ℂ).mapMatrix (m := Cfg3 (2 * L))
  have h1 : ((trace (ev (Pmat w0 w1 (2 * L)) cs ^ m) : ℕ) : ℂ) =
      trace (φ (ev (Pmat w0 w1 (2 * L)) cs ^ m)) := by
    simp [φ, trace]
  have h2 := Pmat_cast (q := q) (w0 := w0) (w1 := w1) hq hL
  change φ (Pmat w0 w1 (2 * L)) = _ at h2
  rw [map_pow, ev_map, h2, ev_cfc, cfc_pow, trace_cfc] at h1
  exact_mod_cast h1

/-- Quadratic form bound for a symmetric nonnegative natural matrix with row sums `≤ b`. -/
theorem re_quad_le_rowLe {N b : ℕ} {P : Matrix (Cfg3 N) (Cfg3 N) ℕ}
    (hSymm : ∀ σ τ, P σ τ = P τ σ) (hRow : RowLe P b) (x : Cfg3 N → ℂ) :
    (star x ⬝ᵥ (P.map (Nat.cast : ℕ → ℂ) *ᵥ x)).re ≤ (b : ℝ) * nsq x := by
  have hterm : ∀ σ τ : Cfg3 N,
      (star (x σ) * ((P σ τ : ℂ) * x τ)).re ≤
        (P σ τ : ℝ) * ((Complex.normSq (x σ) + Complex.normSq (x τ)) / 2) := by
    intro σ τ
    have hre : (star (x σ) * ((P σ τ : ℂ) * x τ)).re =
        (P σ τ : ℝ) * (star (x σ) * x τ).re := by
      rw [mul_left_comm, ← Complex.ofReal_natCast, Complex.re_ofReal_mul]
    rw [hre]
    refine mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _)
    have h0 : 0 ≤ Complex.normSq (x σ - x τ) := Complex.normSq_nonneg _
    have hexp : Complex.normSq (x σ - x τ) =
        Complex.normSq (x σ) + Complex.normSq (x τ) - 2 * (star (x σ) * x τ).re := by
      simp [Complex.normSq_apply]; ring
    linarith
  have h1 : (star x ⬝ᵥ (P.map (Nat.cast : ℕ → ℂ) *ᵥ x)).re =
      ∑ σ, ∑ τ, (star (x σ) * ((P σ τ : ℂ) * x τ)).re := by
    rw [dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl fun σ _ ↦ ?_
    change (star (x σ) * ∑ τ, (P σ τ : ℂ) * x τ).re = _
    rw [Finset.mul_sum, Complex.re_sum]
  rw [h1]
  calc ∑ σ, ∑ τ, (star (x σ) * ((P σ τ : ℂ) * x τ)).re
      ≤ ∑ σ, ∑ τ, (P σ τ : ℝ) * ((Complex.normSq (x σ) + Complex.normSq (x τ)) / 2) :=
        Finset.sum_le_sum fun σ _ ↦ Finset.sum_le_sum fun τ _ ↦ hterm σ τ
    _ = (∑ σ, (∑ τ, (P σ τ : ℝ)) * Complex.normSq (x σ)) / 2 +
        (∑ τ, (∑ σ, (P σ τ : ℝ)) * Complex.normSq (x τ)) / 2 := by
        have hsp : ∀ σ τ : Cfg3 N,
            (P σ τ : ℝ) * ((Complex.normSq (x σ) + Complex.normSq (x τ)) / 2) =
              (P σ τ : ℝ) * Complex.normSq (x σ) / 2 + (P σ τ : ℝ) * Complex.normSq (x τ) / 2 :=
          fun _ _ ↦ by ring
        simp_rw [hsp, Finset.sum_add_distrib, ← Finset.sum_div]
        congr 1
        · congr 1; refine Finset.sum_congr rfl fun σ _ ↦ by rw [Finset.sum_mul]
        · congr 1; rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun τ _ ↦ by rw [Finset.sum_mul]
    _ = ∑ σ, (∑ τ, (P σ τ : ℝ)) * Complex.normSq (x σ) := by
        have hswap : ∑ τ, (∑ σ, (P σ τ : ℝ)) * Complex.normSq (x τ) =
            ∑ σ, (∑ τ, (P σ τ : ℝ)) * Complex.normSq (x σ) :=
          Finset.sum_congr rfl fun σ _ ↦ by
            congr 1; exact Finset.sum_congr rfl fun τ _ ↦ by rw [hSymm τ σ]
        rw [hswap]; ring
    _ ≤ ∑ σ, (b : ℝ) * Complex.normSq (x σ) :=
        Finset.sum_le_sum fun σ _ ↦ mul_le_mul_of_nonneg_right
          (by exact_mod_cast hRow σ) (Complex.normSq_nonneg _)
    _ = (b : ℝ) * nsq x := by
        rw [← Finset.mul_sum, nsq_eq_sum]
        congr 1
        refine Finset.sum_congr rfl fun σ _ ↦ ?_
        rw [Complex.sq_norm]

theorem stoqHam_spectrum_ge {q w0 w1 L : ℕ} (hq : 0 < q) (hL : 1 ≤ L) (i : Cfg3 (2 * L)) :
    -(2 * L * (w0 + w1) : ℝ) / q ≤ (stoqHam_isHermitian q w0 w1 L).eigenvalues i := by
  have hN : 2 ≤ 2 * L := by omega
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  set hH := stoqHam_isHermitian q w0 w1 L
  set x : Cfg3 (2 * L) → ℂ := ⇑(hH.eigenvectorBasis i)
  have hx_eig : stoqHam q w0 w1 L *ᵥ x = (hH.eigenvalues i : ℂ) • x :=
    hH.mulVec_eigenvectorBasis i
  have hnx_one : nsq x = 1 := by
    have hnorm := hH.eigenvectorBasis.orthonormal.1 i
    rw [nsq_eq_sum]
    have hsq : ∑ σ, ‖x σ‖ ^ 2 = ‖hH.eigenvectorBasis i‖ ^ 2 := by
      rw [EuclideanSpace.norm_sq_eq]
    rw [hsq, hnorm, one_pow]
  have hnx : (star x ⬝ᵥ x).re = nsq x := by
    rw [nsq_eq_sum, dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl fun σ _ ↦ ?_
    rw [Pi.star_apply, Complex.star_def, ← Complex.normSq_eq_conj_mul_self,
      Complex.ofReal_re, Complex.sq_norm]
  have hP := re_quad_le_rowLe (Pmat_symm hN) (rowLe_Pmat w0 w1 L) x
  have hid : (star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x)).re =
      (L * (w0 + w1) : ℝ) * nsq x - (q : ℝ) * (star x ⬝ᵥ (stoqHam q w0 w1 L *ᵥ x)).re := by
    rw [Pmat_eq_shift_sub hq hL, sub_mulVec, smul_mulVec, smul_mulVec,
      one_mulVec, dotProduct_sub, dotProduct_smul, dotProduct_smul, Complex.sub_re,
      smul_eq_mul, smul_eq_mul, ← Complex.ofReal_natCast, ← Complex.ofReal_natCast,
      Complex.re_ofReal_mul, Complex.re_ofReal_mul, hnx]
    push_cast; ring
  have hval : (star x ⬝ᵥ (stoqHam q w0 w1 L *ᵥ x)).re = hH.eigenvalues i := by
    rw [hx_eig, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hnx, hnx_one, mul_one]
  rw [hid, hval, hnx_one, mul_one] at hP
  have hmul : (q : ℝ) * (-(2 * L * (w0 + w1) : ℝ) / q) ≤ (q : ℝ) * hH.eigenvalues i := by
    have : (q : ℝ) * (-(2 * L * (w0 + w1) : ℝ) / q) = -(2 * L * (w0 + w1) : ℝ) := by field_simp
    rw [this]; push_cast at hP; linarith
  exact le_of_mul_le_mul_left hmul hq'

/-! ### The upper bound on the small ring (`L = 2`) -/

theorem exp_neg_le_taylor {v : ℝ} (hv : 0 ≤ v) :
    Real.exp (-v) ≤ 1 - v + v ^ 2 / 2 - v ^ 3 / 6 + v ^ 4 / 24 := by
  have h := Real.sum_le_exp_of_nonneg hv 5
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have hp : 0 < 1 - v + v ^ 2 / 2 - v ^ 3 / 6 + v ^ 4 / 24 := by
    nlinarith [sq_nonneg (v ^ 2 - 2 * v), sq_nonneg (v - 1), sq_nonneg (v - 2)]
  rw [Real.exp_neg, inv_le_comm₀ (Real.exp_pos _) hp]
  refine le_trans ?_ h
  rw [inv_le_iff_one_le_mul₀ hp]
  have h6 : 0 ≤ v ^ 6 := by positivity
  have h8 : 0 ≤ v ^ 8 := by positivity
  nlinarith

theorem partition_le {q w0 w1 L W k τ : ℕ} (hq : 0 < q) (hL : 1 ≤ L) {es cs : List ℕ}
    (hk : es.length = k) {β a D T : ℝ} (hβ : 0 ≤ β) (ha : a * q * 2 ^ (k + 1) = β) (hD : 0 < D)
    (hcs : ∀ v : ℝ, ev (3 * L * (w0 + w1) - v : ℝ) cs =
      D * (1 - a * v + (a * v) ^ 2 / 2 - (a * v) ^ 3 / 6 + (a * v) ^ 4 / 24))
    (hc : traceCheck w0 w1 (2 * L) (3 * L * (w0 + w1)) W τ es cs = true)
    (hT : (τ : ℝ) ≤ T * D ^ 2 ^ (k + 1)) :
    gibbsTrace (stoqHam q w0 w1 L) β ≤ Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) * T := by
  subst hk
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have ha0 : 0 ≤ a := by
    by_contra h; push Not at h
    have : a * q * 2 ^ (es.length + 1) < 0 :=
      mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos h hq') (by positivity)
    linarith
  have htr := trace_ev (q := q) (w0 := w0) (w1 := w1) hq hL cs (2 ^ (es.length + 1))
  have hle : ((trace (ev (Pmat w0 w1 (2 * L)) cs ^ 2 ^ (es.length + 1)) : ℕ) : ℝ) ≤ τ := by
    exact_mod_cast traceCheck_spec hL hc
  rw [htr] at hle
  rw [gibbsTrace_eq_sum (stoqHam_isHermitian q w0 w1 L)]
  have hterm (i : Cfg3 (2 * L)) :
      Real.exp (-(β * (stoqHam_isHermitian q w0 w1 L).eigenvalues i)) * D ^ 2 ^ (es.length + 1) ≤
      Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) *
        ev (L * (w0 + w1) - q * (stoqHam_isHermitian q w0 w1 L).eigenvalues i : ℝ) cs ^
          2 ^ (es.length + 1) := by
    set E := (stoqHam_isHermitian q w0 w1 L).eigenvalues i
    set v : ℝ := q * (E + (2 * L * (w0 + w1) : ℝ) / q) with hv
    have hge := stoqHam_spectrum_ge (w0 := w0) (w1 := w1) hq hL i
    have hv0 : 0 ≤ v := by
      refine mul_nonneg hq'.le ?_
      have hge' : -(2 * (L : ℝ) * ((w0 : ℝ) + (w1 : ℝ))) / (q : ℝ) ≤ E := hge
      have hdiv : -(2 * (L : ℝ) * ((w0 : ℝ) + (w1 : ℝ))) / (q : ℝ) =
          -((2 * (L : ℝ) * ((w0 : ℝ) + (w1 : ℝ))) / (q : ℝ)) := neg_div _ _
      linarith
    have e1 : (L * (w0 + w1) - q * E : ℝ) = 3 * L * (w0 + w1) - v := by
      rw [hv]; field_simp; ring
    rw [e1, hcs v, mul_pow, mul_left_comm, mul_comm (D ^ _)]
    refine mul_le_mul_of_nonneg_right ?_ (by positivity)
    have e2 : Real.exp (-(β * E)) =
        Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) *
          Real.exp (-(a * v)) ^ 2 ^ (es.length + 1) := by
      rw [← Real.exp_nat_mul, ← Real.exp_add, ← ha, hv]
      congr 1; push_cast; ring
    rw [e2]
    gcongr
    exact exp_neg_le_taylor (by positivity)
  have hsum := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) ↦ hterm i
  rw [← Finset.sum_mul, ← Finset.mul_sum] at hsum
  refine le_of_mul_le_mul_right (hsum.trans ?_) (by positivity : 0 < D ^ 2 ^ (es.length + 1))
  calc Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) *
        ∑ i, ev (L * (w0 + w1) - q * (stoqHam_isHermitian q w0 w1 L).eigenvalues i : ℝ) cs ^
          2 ^ (es.length + 1)
      ≤ Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) * (T * D ^ 2 ^ (es.length + 1)) :=
        mul_le_mul_of_nonneg_left (hle.trans hT) (Real.exp_pos _).le
    _ = Real.exp (β * ((2 * L * (w0 + w1) : ℝ) / q)) * T * D ^ 2 ^ (es.length + 1) := by ring

/-! ### The variational lower bound on the large ring (`L = 4`) -/

theorem lt_partition {q w0 w1 L w κ₁ κ₂ : ℕ} {V : List (List ℕ)} (hq : 0 < q) (hL : 1 ≤ L)
    (hκ : 0 < κ₂) {β : ℝ} (hβ : 0 < β)
    (hc : rayleighCheck w0 w1 (2 * L) w V κ₁ κ₂ = true) :
    Real.exp (-(β * ((L * (w0 + w1) - (κ₁ : ℝ) / κ₂) / q))) <
      gibbsTrace (stoqHam q w0 w1 L) β := by
  have hN : 2 ≤ 2 * L := by omega
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have hκ' : (0 : ℝ) < κ₂ := by exact_mod_cast hκ
  set x : Cfg3 (2 * L) → ℂ := fun σ ↦ (vent w V (encode3 σ) : ℂ)
  refine exp_lt_gibbsTrace_of_re_dotProduct_lt (stoqHam_isHermitian q w0 w1 L) x ?_ hβ
  simp only [rayleighCheck, seq_eq, sumT_eq, zero_add, decide_eq_true_eq] at hc
  have hskip1 : ∀ s, (if (vent w V s == 0) = true then 0 else vent w V s * vent w V s) =
      vent w V s * vent w V s := fun s ↦ by cases h : vent w V s <;> simp
  have hskip2 : ∀ s, (if (vent w V s == 0) = true then 0 else
      vent w V s * (pdiag w0 w1 (2 * L) s * vent w V s + pOffDiag w0 w1 (2 * L) (vent w V) s)) =
      vent w V s * (pdiag w0 w1 (2 * L) s * vent w V s + pOffDiag w0 w1 (2 * L) (vent w V) s) :=
    fun s ↦ by cases h : vent w V s <;> simp
  simp_rw [hskip1, hskip2] at hc
  rw [← sum_encode3 (N := 2 * L) (fun s ↦ vent w V s * vent w V s),
    ← sum_encode3 (N := 2 * L) (fun s ↦ vent w V s *
      (pdiag w0 w1 (2 * L) s * vent w V s + pOffDiag w0 w1 (2 * L) (vent w V) s))] at hc
  have hPvec : ∀ σ : Cfg3 (2 * L),
      ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x) σ =
        ((pdiag w0 w1 (2 * L) (encode3 σ) * vent w V (encode3 σ) +
          pOffDiag w0 w1 (2 * L) (vent w V) (encode3 σ) : ℕ) : ℂ) := by
    intro σ
    rw [pOffDiag_encode hN (vent w V) σ]
    simp only [mulVec, dotProduct, Matrix.map_apply, Pmat, x, Nat.cast_add, Nat.cast_sum,
      Nat.cast_mul, Nat.cast_ite, Nat.cast_zero, add_mul, Finset.sum_add_distrib, Finset.sum_mul,
      ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    have h1 : (∑ y : Cfg3 (2 * L), ∑ j : Fin (2 * L),
        if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 ∧
            y = raisePair j (finRotate (2 * L) j) σ then
          (bondW w0 w1 j : ℂ) * (vent w V (encode3 y) : ℂ) else 0) =
        ∑ j : Fin (2 * L), if (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2 then
          (bondW w0 w1 j : ℂ) * (vent w V (encode3 (raisePair j (finRotate (2 * L) j) σ)) : ℂ)
        else 0 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      by_cases h : (σ j).val < 2 ∧ (σ (finRotate (2 * L) j)).val < 2
      · simp only [h, true_and, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
      · simp only [← and_assoc, h, false_and, ite_false, Finset.sum_const_zero]
    have h2 : (∑ y : Cfg3 (2 * L), ∑ j : Fin (2 * L),
        if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val ∧
            y = lowerPair j (finRotate (2 * L) j) σ then
          (bondW w0 w1 j : ℂ) * (vent w V (encode3 y) : ℂ) else 0) =
        ∑ j : Fin (2 * L), if 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val then
          (bondW w0 w1 j : ℂ) * (vent w V (encode3 (lowerPair j (finRotate (2 * L) j) σ)) : ℂ)
        else 0 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      by_cases h : 0 < (σ j).val ∧ 0 < (σ (finRotate (2 * L) j)).val
      · simp only [h, true_and, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
      · simp only [← and_assoc, h, false_and, ite_false, Finset.sum_const_zero]
    rw [add_assoc, h1, h2, ← Finset.sum_add_distrib]
  have hQ : (star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x)).re =
      (∑ σ : Cfg3 (2 * L), (vent w V (encode3 σ) : ℝ) *
        ((pdiag w0 w1 (2 * L) (encode3 σ) * vent w V (encode3 σ) +
          pOffDiag w0 w1 (2 * L) (vent w V) (encode3 σ) : ℕ) : ℝ)) := by
    rw [dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl fun σ _ ↦ ?_
    rw [hPvec σ]
    simp only [x, Pi.star_apply, star_natCast]
    rw [← Complex.ofReal_natCast, ← Complex.ofReal_natCast, ← Complex.ofReal_mul,
      Complex.ofReal_re]
  have hN_eq : (star x ⬝ᵥ x).re =
      ∑ σ : Cfg3 (2 * L), (vent w V (encode3 σ) : ℝ) * vent w V (encode3 σ) := by
    simp [x, dotProduct, Complex.re_sum]
  have hE : (star x ⬝ᵥ (stoqHam q w0 w1 L *ᵥ x)).re * q =
      (L * (w0 + w1) : ℝ) * (star x ⬝ᵥ x).re -
        (star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x)).re := by
    have := Pmat_eq_shift_sub (w0 := w0) (w1 := w1) hq hL
    have hdot : star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x) =
        ((L * (w0 + w1) : ℕ) : ℂ) * (star x ⬝ᵥ x) -
          (q : ℂ) * (star x ⬝ᵥ (stoqHam q w0 w1 L *ᵥ x)) := by
      rw [this, sub_mulVec, smul_mulVec, smul_mulVec, one_mulVec,
        dotProduct_sub, dotProduct_smul, dotProduct_smul, smul_eq_mul, smul_eq_mul]
    have hre := congrArg Complex.re hdot
    rw [Complex.sub_re, ← Complex.ofReal_natCast, ← Complex.ofReal_natCast,
      Complex.re_ofReal_mul, Complex.re_ofReal_mul] at hre
    push_cast at hre
    linarith
  have hc' : (κ₁ : ℝ) * (star x ⬝ᵥ x).re <
      (κ₂ : ℝ) * (star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x)).re := by
    rw [hN_eq, hQ]
    exact_mod_cast hc
  refine lt_of_mul_lt_mul_right ?_ hq'.le
  rw [hE]
  have hmul : (L * (w0 + w1) - (κ₁ : ℝ) / κ₂) / q * (star x ⬝ᵥ x).re * q =
      (L * (w0 + w1) : ℝ) * (star x ⬝ᵥ x).re - (κ₁ : ℝ) * (star x ⬝ᵥ x).re / κ₂ := by
    field_simp
  rw [hmul]
  have hdiv : (κ₁ : ℝ) * (star x ⬝ᵥ x).re / κ₂ <
      (star x ⬝ᵥ ((Pmat w0 w1 (2 * L)).map (Nat.cast : ℕ → ℂ) *ᵥ x)).re := by
    rw [div_lt_iff₀ hκ']; linarith
  linarith

/-! ### One-sided purity reduction and `expLow` -/

theorem purities_of_oneSided {d ι : Type} [Fintype d] [DecidableEq d] [Nonempty d] [Fintype ι]
    (R : RPRing d ι) {n : ℕ} (hn : 2 ≤ n) (he : Even n) {β U E s : ℝ} (hβ : 0 < β) (hs : s ≤ 1)
    (hU : R.partitionFunction n β ≤ U) (h₁ : Real.exp (-(β * E)) ≤ R.partitionFunction (2 * n) β)
    (h₂ : Real.exp (-(2 * β * E)) ≤ R.partitionFunction (2 * n) (2 * β))
    (h : (1 - s) * U ^ 2 ≤ Real.exp (-(β * E))) :
    1 - s ≤ R.spatialPurity n β ∧ (1 - s) ^ 2 ≤ R.thermalPurity (2 * n) β := by
  have hZ := R.partitionFunction_pos n β
  have hZ2 := R.partitionFunction_pos (2 * n) β
  have hs' : 0 ≤ 1 - s := by linarith
  have hle : (1 - s) * R.partitionFunction n β ^ 2 ≤ Real.exp (-(β * E)) :=
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hZ.le hU 2) hs').trans h
  have hmom : R.partitionFunction (2 * n) β ≤ R.partitionFunction n β ^ 2 := by
    have := spatialPurity_le_one (ι := fun L ↦ Fin L → d) R.spectrum
      R.hasSpatialMomentBounds hn he hβ
    rw [CertifiedGaps.spatialPurity, div_le_one (pow_pos
      (CertifiedGaps.partitionFunction_pos (ι := fun L ↦ Fin L → d) R.spectrum _ _) 2)] at this
    simpa only [CertifiedGaps.partitionFunction, RPRing.partitionFunction_eq_sum] using this
  constructor
  · rw [RPRing.spatialPurity, le_div_iff₀ (by positivity)]
    exact hle.trans h₁
  · rw [RPRing.thermalPurity, le_div_iff₀ (by positivity)]
    calc (1 - s) ^ 2 * R.partitionFunction (2 * n) β ^ 2
        ≤ (1 - s) ^ 2 * (R.partitionFunction n β ^ 2) ^ 2 := by gcongr
      _ = ((1 - s) * R.partitionFunction n β ^ 2) ^ 2 := by ring
      _ ≤ Real.exp (-(β * E)) ^ 2 := by gcongr
      _ = Real.exp (-(2 * β * E)) := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
      _ ≤ _ := h₂

def expLow (K : ℕ) (z : ℚ) : ℚ :=
  let u := z / K
  (1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600) ^ K

theorem expLow_le {K : ℕ} (hK : 0 < K) {z : ℚ} (h0 : 0 ≤ z) (h1 : z ≤ K) :
    (expLow K z : ℝ) ≤ Real.exp (-z) := by
  have hK' : (0 : ℝ) < K := by exact_mod_cast hK
  set u : ℝ := z / K with hu
  have hu0 : 0 ≤ u := div_nonneg (by exact_mod_cast h0) hK'.le
  have hu1 : u ≤ 1 := (div_le_one hK').2 (by exact_mod_cast h1)
  have h := Real.exp_bound (x := -u) (n := 6) (by rw [abs_neg, abs_of_nonneg hu0]; exact hu1)
    (by norm_num)
  rw [abs_neg, abs_of_nonneg hu0] at h
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have h' := (abs_le.1 h).1
  have h6 : 0 ≤ u ^ 6 := by positivity
  have hpos : 0 ≤ 1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600 := by
    have h2 : u ^ 3 ≤ u ^ 2 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h5 : u ^ 5 ≤ u ^ 4 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h7 : u ^ 6 ≤ u ^ 4 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h8 : 0 ≤ u ^ 4 := by positivity
    have h9 : 0 ≤ u ^ 2 := by positivity
    linarith
  have hle : 1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600 ≤
      Real.exp (-u) := by nlinarith
  have e : Real.exp (-z) = Real.exp (-u) ^ K := by
    rw [← Real.exp_nat_mul]; congr 1; rw [hu]; field_simp
  rw [e, expLow]
  push_cast
  exact pow_le_pow_left₀ hpos hle K

/-! ### Unconditional seed bounds for `SpinOneDimerized.model (9 / 10)` -/

/-- **Unconditional seed inequalities** for `SpinOneDimerized.model (9 / 10)` at `(2, 29/8)`:
`P_s(2, 29/8) ≥ 1 - 6357393e-8` and `P_τ(4, 29/8) ≥ 1 - 12310622e-8`. -/
theorem seedBounds_d9_10 :
    SeedBounds (CertifiedGaps.SpinOneDimerized.model (9 / 10)).spectrum
      2 (29 / 8) 6357393e-8 12310622e-8 := by
  set M := CertifiedGaps.SpinOneDimerized.model (9 / 10 : ℝ)
  set β : ℝ := ((29 / 8 : ℚ) : ℝ)
  set T : ℚ := 124370543 / 500000000
  set s : ℚ := 6357393 / 100000000
  set a : ℚ := 29 / 10240
  have hβ : (0 : ℝ) < β := by norm_num [β]
  -- 1. Upper bound on Z_2(29/8)
  have hU_stoq : gibbsTrace (stoqHam 10 1 19 2) β ≤ Real.exp (β * 8) * (T : ℝ) := by
    have hpart := partition_le (q := 10) (w0 := 1) (w1 := 19) (L := 2) (W := W_d9_10)
      (k := 6) (τ := tau_d9_10) (es := es_d9_10) (cs := cs_d9_10)
      (β := β) (a := (a : ℝ)) (D := (D_d9_10 : ℝ)) (T := (T : ℝ))
      (by norm_num) (by norm_num) rfl hβ.le
      (by norm_num [β, a]) (by norm_num [D_d9_10])
      (fun v ↦ by
        simp only [ev, cs_d9_10, D_d9_10, a]
        push_cast
        ring)
      traceCheck_d9_10
      (by
        have hq : (tau_d9_10 : ℚ) ≤ T * (D_d9_10 : ℚ) ^ (2 ^ (6 + 1)) := by
          norm_num [tau_d9_10, T, D_d9_10]
        exact_mod_cast hq)
    have h8 : (2 * (2 : ℕ) * ((1 : ℕ) + (19 : ℕ)) : ℝ) / (10 : ℕ) = 8 := by norm_num
    rw [h8] at hpart
    exact hpart
  have hU : M.partitionFunction 2 β ≤ Real.exp (β * 8) * (T : ℝ) := by
    rw [partitionFunction_eq_gibbsTrace (by norm_num) β]
    exact hU_stoq
  -- 2. Variational lower bounds on Z_4(29/8) and Z_4(29/4)
  set E : ℝ := ((4 : ℕ) * ((1 : ℕ) + (19 : ℕ) : ℝ) - (kappa1_d9_10 : ℝ) / (kappa2_d9_10 : ℝ)) /
    (10 : ℕ) with hE
  have h1 : Real.exp (-(β * E)) ≤ M.partitionFunction 4 β := by
    rw [partitionFunction_eq_gibbsTrace (by norm_num) β]
    exact (lt_partition (q := 10) (w0 := 1) (w1 := 19) (L := 4) (w := 16)
      (V := V_d9_10) (κ₁ := kappa1_d9_10) (κ₂ := kappa2_d9_10)
      (by norm_num) (by norm_num) (by norm_num [kappa2_d9_10]) hβ rayleighCheck_d9_10).le
  have h2 : Real.exp (-(2 * β * E)) ≤ M.partitionFunction 4 (2 * β) := by
    rw [partitionFunction_eq_gibbsTrace (by norm_num) (2 * β)]
    exact (lt_partition (q := 10) (w0 := 1) (w1 := 19) (L := 4) (w := 16)
      (V := V_d9_10) (κ₁ := kappa1_d9_10) (κ₂ := kappa2_d9_10) (β := 2 * β)
      (by norm_num) (by norm_num) (by norm_num [kappa2_d9_10]) (by linarith)
      rayleighCheck_d9_10).le
  -- 3. Combine via one-sided purity reduction
  set z : ℚ := (29 / 8) * (240 - (kappa1_d9_10 : ℚ) / (kappa2_d9_10 : ℚ)) / 10
  have hz_ineq : (1 - s) * T ^ 2 ≤ expLow 32 z := by
    norm_num [s, T, expLow, z, kappa1_d9_10, kappa2_d9_10]
  have hexp : (1 - (s : ℝ)) * (Real.exp (β * 8) * (T : ℝ)) ^ 2 ≤ Real.exp (-(β * E)) := by
    have hlow : (expLow 32 z : ℝ) ≤ Real.exp (-(z : ℝ)) :=
      expLow_le (by norm_num) (by norm_num [z, kappa1_d9_10, kappa2_d9_10])
        (by norm_num [z, kappa1_d9_10, kappa2_d9_10])
    have hq_r : (1 - (s : ℝ)) * (T : ℝ) ^ 2 ≤ Real.exp (-(z : ℝ)) :=
      (by exact_mod_cast hz_ineq : (1 - (s : ℝ)) * (T : ℝ) ^ 2 ≤ (expLow 32 z : ℝ)).trans hlow
    calc (1 - (s : ℝ)) * (Real.exp (β * 8) * (T : ℝ)) ^ 2
        = Real.exp (β * 8) ^ 2 * ((1 - (s : ℝ)) * (T : ℝ) ^ 2) := by ring
      _ ≤ Real.exp (β * 8) ^ 2 * Real.exp (-(z : ℝ)) := by gcongr
      _ = Real.exp (-(β * E)) := by
        rw [← Real.exp_nat_mul, ← Real.exp_add]
        congr 1
        simp only [β, E, z]
        push_cast
        ring
  obtain ⟨hps, hpt⟩ := purities_of_oneSided M (n := 2) le_rfl (by decide) hβ
    (by norm_num [s]) hU h1 h2 hexp
  have hs_eq : (s : ℝ) = ((6357393e-8 : ℚ) : ℝ) := by norm_num [s]
  have ht_le : 1 - ((12310622e-8 : ℚ) : ℝ) ≤ (1 - (s : ℝ)) ^ 2 := by
    have hq : 1 - (12310622e-8 : ℚ) ≤ (1 - s) ^ 2 := by norm_num [s]
    exact_mod_cast hq
  refine ⟨?_, ?_⟩
  · rw [← hs_eq]
    simpa [M, β, RPRing.spatialPurity, CertifiedGaps.spatialPurity,
      RPRing.partitionFunction_eq_sum, CertifiedGaps.partitionFunction] using hps
  · have hpt' : 1 - ((12310622e-8 : ℚ) : ℝ) ≤ M.thermalPurity 4 β := ht_le.trans hpt
    simpa [M, β, RPRing.thermalPurity, CertifiedGaps.thermalPurity,
      RPRing.partitionFunction_eq_sum, CertifiedGaps.partitionFunction] using hpt'

end Leaderboard.Unconditional.SpinOneDimerized

