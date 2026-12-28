/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGaps.Heisenberg.Hamiltonian
import CertifiedGaps.Spectral.Basic

/-!
# Translation-invariant ring matrix-product states and their transfer matrix

A real tensor `A : d → Matrix χ χ ℝ` (physical index `d`, bond index `χ`) defines on every ring
of `L` sites the matrix-product state

  `ringMPS A L s = Tr (A (s 0) * A (s 1) * ⋯ * A (s (L - 1)))`,

a vector on `Fin L → d` with real amplitudes `ringAmp A L s`, viewed in `ℂ`. This file turns
statements about that vector (its norm, the expectation of a diagonal product observable, the
expectation of a nearest-neighbor ring Hamiltonian) into statements about traces of products of
matrices on the doubled bond space `χ × χ`, whose size does not depend on `L`.

## Definitions

* `ringProd A s`, `ringAmp A L s`, `ringMPS A L`: the ordered product, its trace, and the state.
* `transfer A = ∑ₐ A a ⊗ A a`, the transfer matrix, and
  `weightedTransfer A g = ∑ₐ g a • (A a ⊗ A a)`, the transfer matrix of the one-site diagonal
  operator `g`.
* `twoSiteTransfer A B = ∑ B (a, b) (a', b') • ((A a * A b) ⊗ (A a' * A b'))`, the transfer
  matrix of a two-site operator `B` (only the real parts of its entries enter).

## Main results

* `nsq_ringMPS`: `‖ψ‖² = Tr (T ^ L)`.
* `qform_diagonal_ringMPS`: for on-site weights `f : Fin L → d → ℝ`,
  `⟨ψ, diag (∏ⱼ f j (s j)) ψ⟩ = Tr (E (f 0) * E (f 1) * ⋯ * E (f (L - 1)))` with
  `E g = weightedTransfer A g`. This covers `SᶻSᶻ` correlators and string order parameters.
* `ringAmp_comp_finRotate`: the state is translation invariant.
* `qform_bondOp_ringMPS`: `⟨ψ, B_{j,j+1} ψ⟩ = Tr (E_B * T ^ n)` on the ring of `n + 2` sites,
  for every bond `j` of the ring (the closing bond included).
* `qform_ringHamiltonian_ringMPS`: `⟨ψ, H_{n+2} ψ⟩ = (n + 2) * Tr (E_B * T ^ n)` for the ring
  Hamiltonian `∑ⱼ B_{j,j+1}`, and `qform_hamiltonian_ringMPS`, its instance for the spin-one
  Heisenberg chain.
-/

open Matrix Finset
open scoped Kronecker

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

/-! ### Sums over configurations and ordered products -/

/-- A sum over configurations of `n + 1` sites splits off the first site. -/
theorem sum_fin_cons {ι M : Type*} [Fintype ι] [AddCommMonoid M] {n : ℕ}
    (F : (Fin (n + 1) → ι) → M) :
    ∑ s, F s = ∑ a, ∑ r : Fin n → ι, F (Fin.cons a r) := by
  rw [← Fintype.sum_prod_type', ← (Fin.consEquiv fun _ ↦ ι).sum_comp]
  rfl

/-- The sum over configurations of an ordered product of site-dependent factors is the ordered
product of the site sums (in a possibly noncommutative semiring). -/
theorem sum_prod_ofFn {R ι : Type*} [Semiring R] [Fintype ι] :
    ∀ (L : ℕ) (M : Fin L → ι → R),
      ∑ s : Fin L → ι, (List.ofFn fun j ↦ M j (s j)).prod =
        (List.ofFn fun j ↦ ∑ a, M j a).prod
  | 0, M => by simp
  | L + 1, M => by
    rw [sum_fin_cons]
    simp only [List.ofFn_succ, List.prod_cons, Fin.cons_zero, Fin.cons_succ]
    rw [← sum_prod_ofFn L fun j ↦ M j.succ, Finset.sum_mul_sum]

/-- Scalars factor out of an ordered product. -/
theorem prod_ofFn_smul {R S : Type*} [CommSemiring R] [Semiring S] [Algebra R S] :
    ∀ (L : ℕ) (c : Fin L → R) (X : Fin L → S),
      (List.ofFn fun j ↦ c j • X j).prod = (∏ j, c j) • (List.ofFn X).prod
  | 0, c, X => by simp
  | L + 1, c, X => by
    simp only [List.ofFn_succ, List.prod_cons, Fin.prod_univ_succ]
    rw [prod_ofFn_smul L, smul_mul_smul_comm]

/-- The Kronecker square of an ordered product is the ordered product of the Kronecker
squares. -/
theorem prod_map_kronecker_self {χ : Type*} [Fintype χ] [DecidableEq χ]
    (l : List (Matrix χ χ ℝ)) : (l.map fun X ↦ X ⊗ₖ X).prod = l.prod ⊗ₖ l.prod := by
  induction l with
  | nil => simp
  | cons X l ih => rw [List.map_cons, List.prod_cons, ih, List.prod_cons, mul_kronecker_mul]

/-- The quadratic form of a complex matrix on a real vector, as a real double sum. -/
theorem qform_ofReal {n : Type*} [Fintype n] (M : Matrix n n ℂ) (v : n → ℝ) :
    qform M (fun σ ↦ (v σ : ℂ)) = ∑ σ, ∑ τ, v σ * (M σ τ).re * v τ := by
  simp only [qform, dotProduct, mulVec, Pi.star_apply, map_sum, Finset.mul_sum]
  refine sum_congr rfl fun σ _ ↦ sum_congr rfl fun τ _ ↦ ?_
  simp [mul_assoc]

/-! ### The ring state -/

section State

variable {d : Type} {χ : Type*} [Fintype χ] [DecidableEq χ]

/-- The ordered product `A (s 0) * A (s 1) * ⋯ * A (s (L - 1))` along a configuration. -/
def ringProd (A : d → Matrix χ χ ℝ) {L : ℕ} (s : Fin L → d) : Matrix χ χ ℝ :=
  (List.ofFn fun j ↦ A (s j)).prod

/-- The real amplitude `Tr (A (s 0) * ⋯ * A (s (L - 1)))` of the ring matrix-product state. -/
def ringAmp (A : d → Matrix χ χ ℝ) (L : ℕ) (s : Fin L → d) : ℝ :=
  trace (ringProd A s)

/-- The translation-invariant ring matrix-product state of the real tensor `A` on `L` sites,
`ringMPS A L s = Tr (A (s 0) * ⋯ * A (s (L - 1)))`, as a complex vector. -/
def ringMPS (A : d → Matrix χ χ ℝ) (L : ℕ) : (Fin L → d) → ℂ :=
  fun s ↦ (ringAmp A L s : ℂ)

/-- The transfer matrix `T = ∑ₐ A a ⊗ A a` on the doubled bond space. -/
def transfer [Fintype d] (A : d → Matrix χ χ ℝ) : Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, A a ⊗ₖ A a

/-- The transfer matrix `E g = ∑ₐ g a • (A a ⊗ A a)` of the one-site diagonal operator with
entries `g`. -/
def weightedTransfer [Fintype d] (A : d → Matrix χ χ ℝ) (g : d → ℝ) : Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, g a • (A a ⊗ₖ A a)

/-- The transfer matrix `E_B = ∑ Re B (a, b) (a', b') • ((A a * A b) ⊗ (A a' * A b'))` of a
two-site operator `B`. -/
def twoSiteTransfer [Fintype d] (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) :
    Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, ∑ b, ∑ a', ∑ b', (B (a, b) (a', b')).re • ((A a * A b) ⊗ₖ (A a' * A b'))

variable (A : d → Matrix χ χ ℝ)

/-- The amplitudes of the ring state are the real numbers `ringAmp A L s`. -/
theorem ringMPS_apply {L : ℕ} (s : Fin L → d) : ringMPS A L s = (ringAmp A L s : ℂ) := rfl

/-- The ordered product splits off its first site. -/
theorem ringProd_cons {L : ℕ} (a : d) (r : Fin L → d) :
    ringProd A (Fin.cons a r : Fin (L + 1) → d) = A a * ringProd A r := by
  simp [ringProd, List.ofFn_succ]

omit [Fintype χ] [DecidableEq χ] in
/-- The weight-one transfer matrix is the transfer matrix. -/
theorem weightedTransfer_one [Fintype d] : weightedTransfer A (fun _ ↦ 1) = transfer A := by
  simp [weightedTransfer, transfer]

/-- The Kronecker square of the ordered product along a configuration. -/
theorem ringProd_kronecker_self {L : ℕ} (s : Fin L → d) :
    ringProd A s ⊗ₖ ringProd A s = (List.ofFn fun j ↦ A (s j) ⊗ₖ A (s j)).prod := by
  rw [ringProd, ← prod_map_kronecker_self, List.map_ofFn]
  rfl

/-- The squared amplitude is a trace on the doubled bond space. -/
theorem ringAmp_sq {L : ℕ} (s : Fin L → d) :
    ringAmp A L s ^ 2 = trace ((List.ofFn fun j ↦ A (s j) ⊗ₖ A (s j)).prod) := by
  rw [← ringProd_kronecker_self, trace_kronecker, ringAmp, sq]

/-- The sum over configurations of the Kronecker squares of the ordered products is the `L`-th
power of the transfer matrix. -/
theorem sum_ringProd_kronecker_self [Fintype d] (L : ℕ) :
    ∑ s : Fin L → d, ringProd A s ⊗ₖ ringProd A s = transfer A ^ L := by
  simp only [ringProd_kronecker_self]
  rw [sum_prod_ofFn L fun _ a ↦ A a ⊗ₖ A a]
  simp [transfer, List.ofFn_const]

/-- The weighted sum of squared amplitudes of a ring matrix-product state, for a product weight
`∏ⱼ f j (s j)`, is the trace of the ordered product of the weighted transfer matrices. -/
theorem sum_prod_mul_ringAmp_sq [Fintype d] {L : ℕ} (f : Fin L → d → ℝ) :
    ∑ s : Fin L → d, (∏ j, f j (s j)) * ringAmp A L s ^ 2 =
      trace ((List.ofFn fun j ↦ weightedTransfer A (f j)).prod) := by
  simp only [weightedTransfer]
  rw [← sum_prod_ofFn L fun j a ↦ f j a • (A a ⊗ₖ A a), trace_sum]
  refine sum_congr rfl fun s _ ↦ ?_
  rw [prod_ofFn_smul L (fun j ↦ f j (s j)) fun j ↦ A (s j) ⊗ₖ A (s j), trace_smul, ringAmp_sq,
    smul_eq_mul]

/-- **Diagonal product observables.** For on-site weights `f : Fin L → d → ℝ`, the expectation
of the diagonal operator with entries `∏ⱼ f j (s j)` in the ring matrix-product state is
`Tr (E (f 0) * E (f 1) * ⋯ * E (f (L - 1)))`, `E g = ∑ₐ g a • (A a ⊗ A a)`. -/
theorem qform_diagonal_ringMPS [Fintype d] [DecidableEq d] {L : ℕ} (f : Fin L → d → ℝ) :
    qform (diagonal fun s : Fin L → d ↦ ((∏ j, f j (s j) : ℝ) : ℂ)) (ringMPS A L) =
      trace ((List.ofFn fun j ↦ weightedTransfer A (f j)).prod) := by
  rw [← sum_prod_mul_ringAmp_sq]
  change qform _ (fun s ↦ (ringAmp A L s : ℂ)) = _
  rw [qform_ofReal]
  refine sum_congr rfl fun s _ ↦ ?_
  rw [Finset.sum_eq_single s (fun t _ hts ↦ by simp [Ne.symm hts])
    (fun h ↦ (h (mem_univ s)).elim), diagonal_apply_eq, Complex.ofReal_re]
  ring

/-- **The transfer-matrix formula for the norm**: `‖ψ‖² = Tr (T ^ L)`. -/
theorem nsq_ringMPS [Fintype d] (L : ℕ) : nsq (ringMPS A L) = trace (transfer A ^ L) := by
  have h := sum_prod_mul_ringAmp_sq A (L := L) fun _ _ ↦ 1
  simp only [prod_const_one, one_mul, weightedTransfer_one, List.ofFn_const,
    List.prod_replicate] at h
  rw [← h]
  exact nsq_ofReal _

/-- The norm of the ring state is positive as soon as `Tr (T ^ L)` is. -/
theorem nsq_ringMPS_pos [Fintype d] {L : ℕ} (h : 0 < trace (transfer A ^ L)) :
    0 < nsq (ringMPS A L) :=
  (nsq_ringMPS A L).symm ▸ h

/-! ### Translation invariance -/

/-- The amplitude is invariant under the cyclic shift of the configuration. -/
theorem ringAmp_comp_finRotate {L : ℕ} (s : Fin L → d) :
    ringAmp A L (s ∘ finRotate L) = ringAmp A L s := by
  rcases L with _ | n
  · exact congrArg _ (Subsingleton.elim _ _)
  have h1 : ∀ i : Fin n, finRotate (n + 1) i.castSucc = i.succ := fun i ↦
    finRotate_of_lt i.isLt
  simp only [ringAmp, ringProd]
  rw [List.ofFn_succ', List.concat_eq_append, List.prod_append, List.prod_singleton,
    trace_mul_comm, List.ofFn_succ, List.prod_cons]
  simp [h1]

/-- The ring state is invariant under the cyclic shift of the sites. -/
theorem ringMPS_comp_finRotate {L : ℕ} (s : Fin L → d) :
    ringMPS A L (s ∘ finRotate L) = ringMPS A L s :=
  congrArg (fun x : ℝ ↦ (x : ℂ)) (ringAmp_comp_finRotate A s)

end State

/-! ### Two-site operators -/

section Bond

variable {d : Type} [Fintype d] [DecidableEq d]

omit [Fintype d] in
/-- Relabeling the sites of a ring by a permutation moves an embedded two-site operator. -/
theorem bondOp_comp_perm {L : ℕ} (e : Equiv.Perm (Fin L)) (j k : Fin L)
    (B : Matrix (d × d) (d × d) ℂ) (σ τ : Fin L → d) :
    bondOp j k B (σ ∘ e) (τ ∘ e) = bondOp (e j) (e k) B σ τ := by
  have h : (∀ i, i ≠ j → i ≠ k → σ (e i) = τ (e i)) ↔
      ∀ i, i ≠ e j → i ≠ e k → σ i = τ i := by
    constructor
    · intro h i hj hk
      have := h (e.symm i) (by rintro rfl; simp at hj) (by rintro rfl; simp at hk)
      simpa using this
    · intro h i hj hk
      exact h (e i) (by simpa using hj) (by simpa using hk)
  simp only [bondOp, of_apply, Function.comp_apply, h]

/-- A vector invariant under a relabeling of the sites has the same expectation for a two-site
operator and for its relabeled copy. -/
theorem qform_bondOp_perm {L : ℕ} (e : Equiv.Perm (Fin L)) (j k : Fin L)
    (B : Matrix (d × d) (d × d) ℂ) {v : (Fin L → d) → ℂ} (hv : ∀ σ, v (σ ∘ e) = v σ) :
    qform (bondOp (e j) (e k) B) v = qform (bondOp j k B) v := by
  let E : (Fin L → d) ≃ (Fin L → d) := e.symm.arrowCongr (Equiv.refl d)
  have hE : ∀ σ, E σ = σ ∘ e := fun _ ↦ rfl
  symm
  simp only [qform, dotProduct, mulVec, Pi.star_apply]
  rw [← E.sum_comp]
  congr 1
  refine sum_congr rfl fun σ _ ↦ ?_
  rw [← E.sum_comp]
  simp only [hE, hv, bondOp_comp_perm]

omit [Fintype d] in
/-- The entries of a two-site operator on the first two sites. -/
theorem bondOp_zero_one_cons {n : ℕ} (B : Matrix (d × d) (d × d) ℂ) (a b a' b' : d)
    (r r' : Fin n → d) :
    bondOp (0 : Fin (n + 2)) 1 B (Fin.cons a (Fin.cons b r)) (Fin.cons a' (Fin.cons b' r')) =
      if r = r' then B (a, b) (a', b') else 0 := by
  have h : (∀ i : Fin (n + 2), i ≠ 0 → i ≠ 1 →
      (Fin.cons a (Fin.cons b r) : Fin (n + 2) → d) i =
        (Fin.cons a' (Fin.cons b' r') : Fin (n + 2) → d) i) ↔
      r = r' := by
    constructor
    · intro h
      funext i
      have := h i.succ.succ (Fin.succ_ne_zero _) (by simp [Fin.ext_iff])
      simpa using this
    · rintro rfl i h0 h1
      induction i using Fin.cases with
      | zero => exact (h0 rfl).elim
      | succ i =>
        induction i using Fin.cases with
        | zero => exact (h1 (by simp)).elim
        | succ i => simp
  have h01 : (1 : Fin (n + 2)) = Fin.succ 0 := by simp
  simp only [bondOp, of_apply, h]
  rw [h01]
  simp

variable {χ : Type*} [Fintype χ] [DecidableEq χ] (A : d → Matrix χ χ ℝ)

/-- The expectation of a two-site operator on the first two sites of a ring of `n + 2` sites:
`⟨ψ, B₀₁ ψ⟩ = Tr (E_B * T ^ n)`. -/
theorem qform_bondOp_zero_one_ringMPS (n : ℕ) (B : Matrix (d × d) (d × d) ℂ) :
    qform (bondOp (0 : Fin (n + 2)) 1 B) (ringMPS A (n + 2)) =
      trace (twoSiteTransfer A B * transfer A ^ n) := by
  have key : ∀ a b a' b' : d,
      ∑ r : Fin n → d, trace (A a * (A b * ringProd A r)) * (B (a, b) (a', b')).re *
        trace (A a' * (A b' * ringProd A r)) =
      (B (a, b) (a', b')).re *
        trace ((A a * A b) ⊗ₖ (A a' * A b') * transfer A ^ n) := by
    intro a b a' b'
    rw [← sum_ringProd_kronecker_self, Finset.mul_sum, trace_sum, Finset.mul_sum]
    refine sum_congr rfl fun r _ ↦ ?_
    rw [← mul_kronecker_mul, trace_kronecker, Matrix.mul_assoc (A a),
      Matrix.mul_assoc (A a')]
    ring
  change qform _ (fun s ↦ (ringAmp A (n + 2) s : ℂ)) = _
  rw [qform_ofReal]
  simp only [sum_fin_cons, bondOp_zero_one_cons, ringAmp, ringProd_cons]
  simp only [twoSiteTransfer, Finset.sum_mul, trace_sum, smul_mul_assoc, trace_smul,
    smul_eq_mul, ← key]
  refine sum_congr rfl fun a _ ↦ sum_congr rfl fun b _ ↦ ?_
  rw [sum_comm]
  refine sum_congr rfl fun a' _ ↦ ?_
  rw [sum_comm]
  refine sum_congr rfl fun b' _ ↦ sum_congr rfl fun r _ ↦ ?_
  rw [Finset.sum_eq_single r (fun r' _ h ↦ by simp [Ne.symm h])
    (fun h ↦ (h (mem_univ r)).elim)]
  simp

/-- **Two-site operators.** On the ring of `n + 2` sites every bond `j → j + 1`, the closing bond
included, has the same expectation in the ring matrix-product state:
`⟨ψ, B_{j,j+1} ψ⟩ = Tr (E_B * T ^ n)`. -/
theorem qform_bondOp_ringMPS (n : ℕ) (B : Matrix (d × d) (d × d) ℂ) (j : Fin (n + 2)) :
    qform (bondOp j (finRotate (n + 2) j) B) (ringMPS A (n + 2)) =
      trace (twoSiteTransfer A B * transfer A ^ n) := by
  induction j using Fin.induction with
  | zero =>
    rw [finRotate_apply_zero]
    exact qform_bondOp_zero_one_ringMPS A n B
  | succ i ih =>
    have h : finRotate (n + 2) i.castSucc = i.succ := finRotate_of_lt i.isLt
    rw [← h, qform_bondOp_perm (finRotate (n + 2)) _ _ B (ringMPS_comp_finRotate A), ih]

/-- **The energy of a ring matrix-product state.** For the translation-invariant ring
Hamiltonian `H = ∑ⱼ B_{j,j+1}` on `n + 2` sites, `⟨ψ, H ψ⟩ = (n + 2) * Tr (E_B * T ^ n)`. -/
theorem qform_ringHamiltonian_ringMPS (n : ℕ) (B : Matrix (d × d) (d × d) ℂ) :
    qform (ringHamiltonian B (n + 2)) (ringMPS A (n + 2)) =
      (n + 2 : ℕ) * trace (twoSiteTransfer A B * transfer A ^ n) := by
  rw [ringHamiltonian, qform_sum]
  simp only [qform_bondOp_ringMPS, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]

end Bond

/-! ### The spin-one Heisenberg chain -/

/-- The energy of a ring matrix-product state in the spin-one Heisenberg chain of `n + 2` sites:
`⟨ψ, H ψ⟩ = (n + 2) * Tr (E_h * T ^ n)`, `E_h` the transfer matrix of the exchange `S · S`. -/
theorem qform_hamiltonian_ringMPS {χ : Type*} [Fintype χ] [DecidableEq χ]
    (A : Fin 3 → Matrix χ χ ℝ) (n : ℕ) :
    qform (SpinOneHeisenberg.hamiltonian (n + 2)) (ringMPS A (n + 2)) =
      (n + 2 : ℕ) * trace (twoSiteTransfer A SpinOne.exchange * transfer A ^ n) :=
  qform_ringHamiltonian_ringMPS A n SpinOne.exchange

end CertifiedGroundStates
