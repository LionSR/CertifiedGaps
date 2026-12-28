/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOneEnergyDensity
import CertifiedGaps.Ring.EnergyBound
import CertifiedGaps.Heisenberg.EnergyBound

/-!
# Block decomposition: an upper bound on the ground energy of a long ring

A ring of `m q` sites is cut into `m` consecutive blocks of `q` sites. The product of `m` copies
of a trial vector `φ` of the ring of `q` sites is a trial vector of the long ring, and its energy
differs from `m ⟨H_q⟩_φ` only by the `m` closing bonds of the blocks (removed) and the `m` bonds
joining consecutive blocks (added). For a Hermitian bond with `lo ≤ B ≤ hi` this gives

  `E₀(m q) ≤ m (E₀(q) - lo + hi)`.

For the spin-1 Heisenberg exchange `-2 ≤ S · S ≤ 1`, so the constant is `3`:
`E₀(m q) ≤ m (E₀(q) + 3)` (`SpinOneHeisenberg.ground_mul_le`). Together with the monotonicity of
the energy per site along even lengths, one trial vector on a ring of `q` sites with energy per
site at most `u` bounds the ground energy of *every* even ring:
`E₀(L) ≤ (u + 3 / q) L` (`SpinOneHeisenberg.energy_density_upper_all`).

## Method

The proof goes through the open chain `openChain B L`, the ring without its closing bond:

* `openChain_add`: the open chain of `n + q` sites is the open chain of the first `n` sites, plus
  that of the last `q` sites, plus the junction bond `n - 1 → n`;
* `qform_liftL`, `qform_liftR`, `nsq_prodVec`: on a product vector `ψ ⊗ φ` an operator of one
  block has the expectation of that block times the squared norm of the other;
* `exists_open_trial_mul`: by induction, `m` copies of `φ` have open-chain energy at most
  `m a + (m - 1) hi` if `φ` has open-chain energy at most `a`;
* `exists_ring_trial_mul`: removing the closing bond of the short ring costs `-lo`, adding the one
  of the long ring costs `hi`.
-/

open Matrix
open scoped Kronecker

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

variable {d : Type} [Fintype d] [DecidableEq d]

/-! ### Sums supported on the last site -/

/-- A sum over the sites supported on the last site `j + 1 = L`. -/
theorem sum_ite_last {M : Type*} [AddCommMonoid M] {L : ℕ} (hL : 1 ≤ L) (x : M) :
    ∑ j : Fin L, (if j.val + 1 = L then x else 0) = x := by
  rw [Finset.sum_eq_single (⟨L - 1, by omega⟩ : Fin L)]
  · rw [ite_eq_left (by simp only; omega)]
  · intro j _ hj
    rw [ite_eq_right]
    intro h
    exact hj (Fin.ext (by simp only; omega))
  · simp

/-- An upper bound on a family of operators holds for the member at the last site. -/
theorem qform_sum_ite_last_le {α : Type*} [Fintype α] {L : ℕ} (hL : 1 ≤ L)
    (A : Fin L → Matrix α α ℂ) {b : ℝ} (h : ∀ j x, qform (A j) x ≤ b * nsq x) (x : α → ℂ) :
    qform (∑ j : Fin L, if j.val + 1 = L then A j else 0) x ≤ b * nsq x := by
  have := qform_sum_le Finset.univ (A := fun j : Fin L ↦ if j.val + 1 = L then A j else 0)
    (b := fun j ↦ if j.val + 1 = L then b else 0) (fun j _ y ↦ by
      split_ifs
      · exact h j y
      · simp [qform]) x
  rwa [sum_ite_last hL] at this

/-- A lower bound on a family of operators holds for the member at the last site. -/
theorem le_qform_sum_ite_last {α : Type*} [Fintype α] {L : ℕ} (hL : 1 ≤ L)
    (A : Fin L → Matrix α α ℂ) {a : ℝ} (h : ∀ j x, a * nsq x ≤ qform (A j) x) (x : α → ℂ) :
    a * nsq x ≤ qform (∑ j : Fin L, if j.val + 1 = L then A j else 0) x := by
  have := le_qform_sum Finset.univ (A := fun j : Fin L ↦ if j.val + 1 = L then A j else 0)
    (a := fun j ↦ if j.val + 1 = L then a else 0) (fun j _ y ↦ by
      split_ifs
      · exact h j y
      · simp [qform]) x
  rwa [sum_ite_last hL] at this

/-! ### The open chain and the closing bond -/

/-- The open chain `∑_{j < L - 1} B_{j,j+1}`: the ring without its closing bond `L - 1 → 0`. -/
def openChain (B : Matrix (d × d) (d × d) ℂ) (L : ℕ) : Matrix (Fin L → d) (Fin L → d) ℂ :=
  ∑ j : Fin L, if j.val + 1 = L then 0 else bondOp j (finRotate L j) B

/-- The closing bond `B_{L-1,0}` of the ring. -/
def closingBond (B : Matrix (d × d) (d × d) ℂ) (L : ℕ) : Matrix (Fin L → d) (Fin L → d) ℂ :=
  ∑ j : Fin L, if j.val + 1 = L then bondOp j (finRotate L j) B else 0

omit [Fintype d] in
/-- The ring is the open chain plus the closing bond. -/
theorem ringHamiltonian_eq_openChain_add (B : Matrix (d × d) (d × d) ℂ) (L : ℕ) :
    ringHamiltonian B L = openChain B L + closingBond B L := by
  rw [ringHamiltonian, openChain, closingBond, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ ↦ ?_
  split_ifs <;> simp

/-- The closing bond inherits an upper bound of the bond operator. -/
theorem qform_closingBond_le {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {b : ℝ}
    (hb : ∀ y, qform B y ≤ b * nsq y) {L : ℕ} (hL : 2 ≤ L) (x : (Fin L → d) → ℂ) :
    qform (closingBond B L) x ≤ b * nsq x :=
  qform_sum_ite_last_le (by omega) _
    (fun j y ↦ qform_bondOp_le (ne_finRotate hL j) hB hb y) x

/-- The closing bond inherits a lower bound of the bond operator. -/
theorem le_qform_closingBond {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {a : ℝ}
    (ha : ∀ y, a * nsq y ≤ qform B y) {L : ℕ} (hL : 2 ≤ L) (x : (Fin L → d) → ℂ) :
    a * nsq x ≤ qform (closingBond B L) x :=
  le_qform_sum_ite_last (by omega) _
    (fun j y ↦ le_qform_bondOp (ne_finRotate hL j) hB ha y) x

/-! ### Product vectors and operators of one block -/

section Product

variable {n q : ℕ}

/-- The product vector `ψ ⊗ φ` on `n + q` sites: `ψ` on the first `n` sites, `φ` on the last
`q`. -/
def prodVec (ψ : (Fin n → d) → ℂ) (φ : (Fin q → d) → ℂ) : (Fin (n + q) → d) → ℂ :=
  fun σ ↦ ψ ((Fin.appendEquiv n q).symm σ).1 * φ ((Fin.appendEquiv n q).symm σ).2

/-- The operator `A ⊗ C` on `n + q` sites: `A` on the first `n` sites, `C` on the last `q`. -/
def blockOp (A : Matrix (Fin n → d) (Fin n → d) ℂ) (C : Matrix (Fin q → d) (Fin q → d) ℂ) :
    Matrix (Fin (n + q) → d) (Fin (n + q) → d) ℂ :=
  (A ⊗ₖ C).submatrix (Fin.appendEquiv n q).symm (Fin.appendEquiv n q).symm

/-- An operator of the first `n` sites, acting on `n + q` sites. -/
def liftL (A : Matrix (Fin n → d) (Fin n → d) ℂ) :
    Matrix (Fin (n + q) → d) (Fin (n + q) → d) ℂ :=
  blockOp A 1

/-- An operator of the last `q` sites, acting on `n + q` sites. -/
def liftR (C : Matrix (Fin q → d) (Fin q → d) ℂ) :
    Matrix (Fin (n + q) → d) (Fin (n + q) → d) ℂ :=
  blockOp 1 C

omit [Fintype d] [DecidableEq d] in
/-- The entries of `A ⊗ C`. -/
theorem blockOp_apply (A : Matrix (Fin n → d) (Fin n → d) ℂ)
    (C : Matrix (Fin q → d) (Fin q → d) ℂ) (σ τ : Fin (n + q) → d) :
    blockOp A C σ τ = A (fun i ↦ σ (Fin.castAdd q i)) (fun i ↦ τ (Fin.castAdd q i)) *
      C (fun i ↦ σ (Fin.natAdd n i)) (fun i ↦ τ (Fin.natAdd n i)) := rfl

omit [Fintype d] in
/-- `liftL` is additive. -/
theorem liftL_sum {ι : Type*} (s : Finset ι) (A : ι → Matrix (Fin n → d) (Fin n → d) ℂ) :
    liftL (q := q) (∑ i ∈ s, A i) = ∑ i ∈ s, liftL (A i) := by
  ext σ τ
  simp only [liftL, blockOp_apply, Matrix.sum_apply, Finset.sum_mul]

omit [Fintype d] in
/-- `liftR` is additive. -/
theorem liftR_sum {ι : Type*} (s : Finset ι) (C : ι → Matrix (Fin q → d) (Fin q → d) ℂ) :
    liftR (n := n) (∑ i ∈ s, C i) = ∑ i ∈ s, liftR (C i) := by
  ext σ τ
  simp only [liftR, blockOp_apply, Matrix.sum_apply, Finset.mul_sum]

omit [Fintype d] in
@[simp] theorem liftL_zero : liftL (q := q) (0 : Matrix (Fin n → d) (Fin n → d) ℂ) = 0 := by
  ext σ τ
  simp [liftL, blockOp_apply]

omit [Fintype d] in
@[simp] theorem liftR_zero : liftR (n := n) (0 : Matrix (Fin q → d) (Fin q → d) ℂ) = 0 := by
  ext σ τ
  simp [liftR, blockOp_apply]

/-- `⟪φ, φ⟫ = ‖φ‖²` as a complex number. -/
theorem star_dotProduct_self {α : Type*} [Fintype α] (φ : α → ℂ) :
    star φ ⬝ᵥ φ = ((nsq φ : ℝ) : ℂ) := by
  rw [nsq_eq_sum]
  simp only [dotProduct, Pi.star_apply]
  push_cast
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [RCLike.star_def, Complex.conj_mul']

omit [DecidableEq d] in
/-- **Expectations factorize on product vectors**: `⟪ψ ⊗ φ, (A ⊗ C)(ψ ⊗ φ)⟫ = ⟪ψ, A ψ⟫ ⟪φ, C φ⟫`. -/
theorem star_prodVec_dotProduct_blockOp (A : Matrix (Fin n → d) (Fin n → d) ℂ)
    (C : Matrix (Fin q → d) (Fin q → d) ℂ) (ψ : (Fin n → d) → ℂ) (φ : (Fin q → d) → ℂ) :
    star (prodVec ψ φ) ⬝ᵥ (blockOp A C *ᵥ prodVec ψ φ) =
      (star ψ ⬝ᵥ (A *ᵥ ψ)) * (star φ ⬝ᵥ (C *ᵥ φ)) := by
  simp only [dotProduct, mulVec, Pi.star_apply]
  rw [← (Fin.appendEquiv n q).sum_comp, Fintype.sum_prod_type, Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun a _ ↦ Finset.sum_congr rfl fun b _ ↦ ?_
  rw [← (Fin.appendEquiv n q).sum_comp, Fintype.sum_prod_type]
  simp only [blockOp, submatrix_apply, Equiv.symm_apply_apply, prodVec]
  rw [mul_mul_mul_comm, Finset.sum_mul_sum, star_mul', Finset.mul_sum]
  simp only [Finset.mul_sum, kroneckerMap_apply]
  refine Finset.sum_congr rfl fun c _ ↦ Finset.sum_congr rfl fun e _ ↦ ?_
  ring

/-- An operator of the first block has its own expectation times the squared norm of the
second factor. -/
theorem qform_liftL (A : Matrix (Fin n → d) (Fin n → d) ℂ) (ψ : (Fin n → d) → ℂ)
    (φ : (Fin q → d) → ℂ) : qform (liftL A) (prodVec ψ φ) = qform A ψ * nsq φ := by
  simp only [qform, liftL, RCLike.re_to_complex]
  rw [star_prodVec_dotProduct_blockOp, one_mulVec, star_dotProduct_self, Complex.re_mul_ofReal]

/-- An operator of the second block has its own expectation times the squared norm of the
first factor. -/
theorem qform_liftR (C : Matrix (Fin q → d) (Fin q → d) ℂ) (ψ : (Fin n → d) → ℂ)
    (φ : (Fin q → d) → ℂ) : qform (liftR C) (prodVec ψ φ) = nsq ψ * qform C φ := by
  simp only [qform, liftR, RCLike.re_to_complex]
  rw [star_prodVec_dotProduct_blockOp, one_mulVec, star_dotProduct_self, Complex.re_ofReal_mul]

omit [DecidableEq d] in
/-- The squared norm of a product vector. -/
theorem nsq_prodVec (ψ : (Fin n → d) → ℂ) (φ : (Fin q → d) → ℂ) :
    nsq (prodVec ψ φ) = nsq ψ * nsq φ := by
  classical
  have h : (1 : Matrix (Fin (n + q) → d) (Fin (n + q) → d) ℂ) = blockOp 1 1 := by
    rw [blockOp, one_kronecker_one, submatrix_one_equiv]
  rw [← qform_one (prodVec ψ φ), h]
  exact (qform_liftL 1 ψ φ).trans (by rw [qform_one ψ])

/-! ### Bonds inside a block -/

omit [Fintype d] in
/-- A bond inside the first block is the lift of the bond of that block. -/
theorem bondOp_castAdd (j k : Fin n) (B : Matrix (d × d) (d × d) ℂ) :
    bondOp (Fin.castAdd q j) (Fin.castAdd q k) B = liftL (bondOp j k B) := by
  ext σ τ
  have key : (∀ i, i ≠ Fin.castAdd q j → i ≠ Fin.castAdd q k → σ i = τ i) ↔
      (∀ i : Fin n, i ≠ j → i ≠ k → σ (Fin.castAdd q i) = τ (Fin.castAdd q i)) ∧
        (fun i ↦ σ (Fin.natAdd n i)) = fun i ↦ τ (Fin.natAdd n i) := by
    constructor
    · refine fun h ↦ ⟨fun i hj hk ↦ h _ (by simpa using hj) (by simpa using hk), ?_⟩
      funext i
      refine h _ ?_ ?_ <;> (rw [Ne, Fin.ext_iff]; simp only [Fin.val_natAdd, Fin.val_castAdd])
      · have := j.isLt; omega
      · have := k.isLt; omega
    · rintro ⟨h₁, h₂⟩ i
      induction i using Fin.addCases with
      | left i => exact fun hj hk ↦ h₁ i (by simpa using hj) (by simpa using hk)
      | right i => exact fun _ _ ↦ congrFun h₂ i
  simp only [bondOp, of_apply, liftL, blockOp_apply, Matrix.one_apply, key]
  split_ifs <;> simp_all

omit [Fintype d] in
/-- A bond inside the second block is the lift of the bond of that block. -/
theorem bondOp_natAdd (j k : Fin q) (B : Matrix (d × d) (d × d) ℂ) :
    bondOp (Fin.natAdd n j) (Fin.natAdd n k) B = liftR (bondOp j k B) := by
  ext σ τ
  have key : (∀ i, i ≠ Fin.natAdd n j → i ≠ Fin.natAdd n k → σ i = τ i) ↔
      (fun i ↦ σ (Fin.castAdd q i)) = (fun i ↦ τ (Fin.castAdd q i)) ∧
        ∀ i : Fin q, i ≠ j → i ≠ k → σ (Fin.natAdd n i) = τ (Fin.natAdd n i) := by
    constructor
    · refine fun h ↦ ⟨?_, fun i hj hk ↦ h _ (by simpa using hj) (by simpa using hk)⟩
      funext i
      refine h _ ?_ ?_ <;> (rw [Ne, Fin.ext_iff]; simp only [Fin.val_natAdd, Fin.val_castAdd])
      · have := i.isLt; omega
      · have := i.isLt; omega
    · rintro ⟨h₁, h₂⟩ i
      induction i using Fin.addCases with
      | left i => exact fun _ _ ↦ congrFun h₁ i
      | right i => exact fun hj hk ↦ h₂ i (by simpa using hj) (by simpa using hk)
  simp only [bondOp, of_apply, liftR, blockOp_apply, Matrix.one_apply, key]
  split_ifs <;> simp_all

/-! ### Cutting the open chain -/

/-- The bond `n - 1 → n` joining the two blocks of the chain of `n + q` sites. -/
def junction (B : Matrix (d × d) (d × d) ℂ) (n q : ℕ) :
    Matrix (Fin (n + q) → d) (Fin (n + q) → d) ℂ :=
  ∑ j : Fin n, if j.val + 1 = n then
    bondOp (Fin.castAdd q j) (finRotate (n + q) (Fin.castAdd q j)) B else 0

/-- The junction bond inherits an upper bound of the bond operator. -/
theorem qform_junction_le {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {b : ℝ}
    (hb : ∀ y, qform B y ≤ b * nsq y) (hn : 1 ≤ n) (hq : 1 ≤ q) (x : (Fin (n + q) → d) → ℂ) :
    qform (junction B n q) x ≤ b * nsq x :=
  qform_sum_ite_last_le hn _
    (fun j y ↦ qform_bondOp_le (ne_finRotate (by omega) _) hB hb y) x

omit [Fintype d] in
/-- **Cutting the open chain**: the open chain of `n + q` sites is the sum of the open chains of
the two blocks and of the junction bond. -/
theorem openChain_add (B : Matrix (d × d) (d × d) ℂ) (hq : 1 ≤ q) :
    openChain B (n + q) = liftL (openChain B n) + liftR (openChain B q) + junction B n q := by
  rw [openChain, Fin.sum_univ_add, openChain, openChain, liftL_sum, liftR_sum, junction,
    add_right_comm, ← Finset.sum_add_distrib]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    have hj := j.isLt
    rw [ite_eq_right (by simp only [Fin.val_castAdd]; omega)]
    split_ifs with h
    · rw [liftL_zero, zero_add]
    · have hrot : finRotate (n + q) (Fin.castAdd q j) = Fin.castAdd q (finRotate n j) := by
        apply Fin.ext
        rw [val_finRotate, Fin.val_castAdd, Fin.val_castAdd, val_finRotate, ite_eq_right h,
          ite_eq_right (by omega)]
      rw [hrot, bondOp_castAdd, add_zero]
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    have hj := j.isLt
    by_cases h : j.val + 1 = q
    · rw [ite_eq_left (by simp only [Fin.val_natAdd]; omega), ite_eq_left h, liftR_zero]
    · have hrot : finRotate (n + q) (Fin.natAdd n j) = Fin.natAdd n (finRotate q j) := by
        apply Fin.ext
        rw [val_finRotate, Fin.val_natAdd, Fin.val_natAdd, val_finRotate, ite_eq_right h,
          ite_eq_right (by omega)]
        omega
      rw [ite_eq_right (by simp only [Fin.val_natAdd]; omega), ite_eq_right h, hrot, bondOp_natAdd]

/-- The open-chain energy of a product vector: the two block energies plus one junction bond. -/
theorem qform_openChain_prodVec_le {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {b : ℝ}
    (hb : ∀ y, qform B y ≤ b * nsq y) (hn : 1 ≤ n) (hq : 1 ≤ q) {ψ : (Fin n → d) → ℂ}
    {φ : (Fin q → d) → ℂ} {a₁ a₂ : ℝ} (hψ : qform (openChain B n) ψ ≤ a₁ * nsq ψ)
    (hφ : qform (openChain B q) φ ≤ a₂ * nsq φ) :
    qform (openChain B (n + q)) (prodVec ψ φ) ≤ (a₁ + a₂ + b) * nsq (prodVec ψ φ) := by
  have hJ := qform_junction_le hB hb hn hq (prodVec ψ φ)
  rw [openChain_add B hq, qform_add_left, qform_add_left, qform_liftL, qform_liftR]
  rw [nsq_prodVec] at hJ ⊢
  nlinarith [mul_le_mul_of_nonneg_right hψ (nsq_nonneg φ),
    mul_le_mul_of_nonneg_left hφ (nsq_nonneg ψ)]

end Product

/-! ### Many blocks -/

/-- **Open chain of `m` blocks.** If `φ` has open-chain energy at most `a` on `q` sites and the
bond satisfies `B ≤ hi`, there is a trial vector on `m q` sites (the product of `m` copies of
`φ`) with open-chain energy at most `m a + (m - 1) hi`. -/
theorem exists_open_trial_mul {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {hi : ℝ}
    (hhi : ∀ y, qform B y ≤ hi * nsq y) {q : ℕ} (hq : 1 ≤ q) {φ : (Fin q → d) → ℂ}
    (hpos : 0 < nsq φ) {a : ℝ} (hφ : qform (openChain B q) φ ≤ a * nsq φ) {m : ℕ}
    (hm : 1 ≤ m) :
    ∃ Ψ : (Fin (m * q) → d) → ℂ, 0 < nsq Ψ ∧
      qform (openChain B (m * q)) Ψ ≤ (m * a + (m - 1) * hi) * nsq Ψ := by
  induction m, hm using Nat.le_induction with
  | base =>
    have key : ∀ N, N = q → ∃ Ψ : (Fin N → d) → ℂ, 0 < nsq Ψ ∧
        qform (openChain B N) Ψ ≤ (((1 : ℕ) : ℝ) * a + (((1 : ℕ) : ℝ) - 1) * hi) * nsq Ψ := by
      rintro _ rfl
      exact ⟨φ, hpos, by simpa using hφ⟩
    exact key _ (one_mul q)
  | succ m hm ih =>
    obtain ⟨Ψ, hΨpos, hΨ⟩ := ih
    have key : ∀ N, N = m * q + q → ∃ Ψ' : (Fin N → d) → ℂ, 0 < nsq Ψ' ∧
        qform (openChain B N) Ψ' ≤
          (((m + 1 : ℕ) : ℝ) * a + (((m + 1 : ℕ) : ℝ) - 1) * hi) * nsq Ψ' := by
      rintro _ rfl
      have hmq : 1 ≤ m * q := Nat.mul_pos (by omega) (by omega)
      refine ⟨prodVec Ψ φ, ?_, ?_⟩
      · rw [nsq_prodVec]
        exact mul_pos hΨpos hpos
      · refine (qform_openChain_prodVec_le hB hhi hmq hq hΨ hφ).trans (le_of_eq ?_)
        push_cast
        ring
    exact key _ (Nat.succ_mul m q)

/-- **Ring of `m` blocks.** If `φ` has energy at most `a` on the ring of `q ≥ 2` sites and the
bond satisfies `lo ≤ B ≤ hi`, there is a trial vector on the ring of `m q` sites with energy at
most `m (a - lo + hi)`: each block loses its closing bond (at most `-lo`) and gains the bond to
the next block (at most `hi`). -/
theorem exists_ring_trial_mul {B : Matrix (d × d) (d × d) ℂ} (hB : B.IsHermitian) {lo hi : ℝ}
    (hlo : ∀ y, lo * nsq y ≤ qform B y) (hhi : ∀ y, qform B y ≤ hi * nsq y) {q m : ℕ}
    (hq : 2 ≤ q) (hm : 1 ≤ m) {φ : (Fin q → d) → ℂ} (hpos : 0 < nsq φ) {a : ℝ}
    (hφ : qform (ringHamiltonian B q) φ ≤ a * nsq φ) :
    ∃ Ψ : (Fin (m * q) → d) → ℂ, 0 < nsq Ψ ∧
      qform (ringHamiltonian B (m * q)) Ψ ≤ m * (a - lo + hi) * nsq Ψ := by
  have hopen : qform (openChain B q) φ ≤ (a - lo) * nsq φ := by
    rw [ringHamiltonian_eq_openChain_add, qform_add_left] at hφ
    linarith [le_qform_closingBond hB hlo hq φ]
  obtain ⟨Ψ, hΨpos, hΨ⟩ := exists_open_trial_mul hB hhi (by omega) hpos hopen hm
  refine ⟨Ψ, hΨpos, ?_⟩
  have hmq : 2 ≤ m * q := le_trans hq (Nat.le_mul_of_pos_left q (by omega))
  rw [ringHamiltonian_eq_openChain_add, qform_add_left]
  linarith [qform_closingBond_le hB hhi hmq Ψ]

/-! ### The spin-1 Heisenberg ring -/

namespace SpinOneHeisenberg

open CertifiedGaps.SpinOneHeisenberg

/-- **The exchange is at least minus two**: `-2 ≤ S · S`. -/
theorem le_qform_exchange (y : Fin 3 × Fin 3 → ℂ) : (-2 : ℝ) * nsq y ≤ qform SpinOne.exchange y :=
  le_qform_of_prod_eq_zero SpinOne.exchange_isHermitian exchange_poly
    (by intro r hr; simp only [List.mem_cons, List.not_mem_nil, or_false] at hr
        rcases hr with rfl | rfl | rfl <;> norm_num) y

/-- Every level is the energy of a nonzero vector: its eigenvector. -/
theorem exists_trial_of_spectrum_le {q : ℕ} {a : ℝ} (ha : ∃ k, spectrum q k ≤ a) :
    ∃ φ : (Fin q → Fin 3) → ℂ, 0 < nsq φ ∧ qform (hamiltonian q) φ ≤ a * nsq φ := by
  obtain ⟨k, hk⟩ := ha
  have hn : nsq (eigU (hamiltonian_isHermitian q) *ᵥ Pi.single k (1 : ℂ)) = 1 := by
    rw [nsq_eigU, nsq_eq_sum, Finset.sum_eq_single k (fun i _ hi ↦ by simp [hi]) (by simp)]
    simp
  refine ⟨eigU (hamiltonian_isHermitian q) *ᵥ Pi.single k 1, by rw [hn]; exact one_pos, ?_⟩
  rw [hn, qform_eigU, Finset.sum_eq_single k (fun i _ hi ↦ by simp [hi]) (by simp)]
  simpa [CertifiedGaps.SpinOneHeisenberg.spectrum] using hk

/-- **Trial vector on `m` blocks.** A trial vector of energy at most `a` on the ring of `q ≥ 2`
sites gives one of energy at most `m (a + 3)` on the ring of `m q` sites. -/
theorem exists_trial_mul {q m : ℕ} (hq : 2 ≤ q) (hm : 1 ≤ m) {φ : (Fin q → Fin 3) → ℂ}
    (hpos : 0 < nsq φ) {a : ℝ} (hφ : qform (hamiltonian q) φ ≤ a * nsq φ) :
    ∃ Ψ : (Fin (m * q) → Fin 3) → ℂ, 0 < nsq Ψ ∧
      qform (hamiltonian (m * q)) Ψ ≤ m * (a + 3) * nsq Ψ := by
  obtain ⟨Ψ, hΨpos, hΨ⟩ := exists_ring_trial_mul SpinOne.exchange_isHermitian le_qform_exchange
    qform_exchange_le hq hm hpos hφ
  exact ⟨Ψ, hΨpos, hΨ.trans (le_of_eq (by ring))⟩

/-- **Block decomposition bound** `E₀(m q) ≤ m (E₀(q) + 3)`: if the ring of `q ≥ 2` sites has a
level at most `a`, the ring of `m q` sites has a level at most `m (a + 3)`. -/
theorem ground_mul_le {q m : ℕ} (hq : 2 ≤ q) (hm : 1 ≤ m) {a : ℝ}
    (ha : ∃ k, spectrum q k ≤ a) : ∃ k, spectrum (m * q) k ≤ m * (a + 3) := by
  obtain ⟨φ, hpos, hφ⟩ := exists_trial_of_spectrum_le ha
  obtain ⟨Ψ, hΨpos, hΨ⟩ := exists_trial_mul hq hm hpos hφ
  exact exists_spectrum_le hΨpos hΨ

/-- The block decomposition bound with the constant `4 = 2 ‖S · S‖`. -/
theorem ground_mul_le_four {q m : ℕ} (hq : 2 ≤ q) (hm : 1 ≤ m) {a : ℝ}
    (ha : ∃ k, spectrum q k ≤ a) : ∃ k, spectrum (m * q) k ≤ m * (a + 4) := by
  obtain ⟨k, hk⟩ := ground_mul_le hq hm ha
  have hm0 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  exact ⟨k, hk.trans (by nlinarith)⟩

/-- **Energy per site of every even ring from one trial vector.** A trial vector on the ring of
`q ≥ 2` sites with energy per site at most `u` bounds the ground energy of every even ring of
`L ≥ 2` sites: `E₀(L) ≤ (u + 3 / q) L`. (No relation between `L` and `q` and no parity of `q` is
needed: the ring of `L q` sites is cut into `L` blocks, and the energy per site decreases from
the even length `L q` down to its even divisor `L`.) -/
theorem energy_density_upper_all {q : ℕ} (hq : 2 ≤ q) {φ : (Fin q → Fin 3) → ℂ} {u : ℝ}
    (hpos : 0 < nsq φ) (hφ : qform (hamiltonian q) φ ≤ u * q * nsq φ) {L : ℕ} (hL : 2 ≤ L)
    (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧ spectrum L m₀ ≤ (u + 3 / q) * L := by
  obtain ⟨Ψ, hΨpos, hΨ⟩ := exists_trial_mul hq (by omega : 1 ≤ L) hpos hφ
  obtain ⟨m₀, hmin, hm₀⟩ := energy_density_upper hL (Nat.le_mul_of_pos_right L (by omega)) hLe
    (hLe.mul_right q) hΨpos hΨ
  refine ⟨m₀, hmin, hm₀.trans (le_of_eq ?_)⟩
  have hL0 : (L : ℝ) ≠ 0 := by exact_mod_cast (by omega : L ≠ 0)
  have hq0 : (q : ℝ) ≠ 0 := by exact_mod_cast (by omega : q ≠ 0)
  push_cast
  field_simp

/-- The same bound with the constant `4 = 2 ‖S · S‖`: `E₀(L) ≤ (u + 4 / q) L`. -/
theorem energy_density_upper_all_four {q : ℕ} (hq : 2 ≤ q) {φ : (Fin q → Fin 3) → ℂ} {u : ℝ}
    (hpos : 0 < nsq φ) (hφ : qform (hamiltonian q) φ ≤ u * q * nsq φ) {L : ℕ} (hL : 2 ≤ L)
    (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧ spectrum L m₀ ≤ (u + 4 / q) * L := by
  obtain ⟨m₀, hmin, hm₀⟩ := energy_density_upper_all hq hpos hφ hL hLe
  refine ⟨m₀, hmin, hm₀.trans ?_⟩
  have hq0 : (0 : ℝ) < q := by exact_mod_cast (by omega : 0 < q)
  have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
  have : (3 : ℝ) / q ≤ 4 / q := div_le_div_of_nonneg_right (by norm_num) hq0.le
  nlinarith

end SpinOneHeisenberg

end CertifiedGroundStates
