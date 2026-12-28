/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.CollatzWielandt
import CertifiedGaps.Heisenberg.WordBand
import CertifiedGaps.Spectral.OperatorBounds

/-!
# Collatz–Wielandt lower bound on the spectrum of the spin-1 Heisenberg ring

On an even ring the sublattice rotation (`S^± → -S^±` on the odd sites) turns the Heisenberg
ring in the `S^z` basis, `hamiltonianZ L`, into the integer matrix

  `H' = ∑ⱼ [SᶻⱼSᶻⱼ₊₁ - (S⁺ⱼS⁻ⱼ₊₁ + S⁻ⱼS⁺ⱼ₊₁)/2]`,

which is real symmetric with nonpositive off-diagonal entries. One entrywise inequality
`ℓ v ≤ H' v` with a positive vector `v` therefore bounds the whole spectrum of the ring from
below (`CertifiedGroundStates.CollatzWielandt.le_quadratic_complex`). The inequality is the output
of
`code/rigorous-rg/scripts/cw_certify_spin1.jl`.

## Main definitions

* `rotatedZ L = ∑ⱼ bondOp j (j + 1) twistedExchangeZ`, the integer matrix `H'`, where
  `twistedExchangeZ` is `exchangeZ` with the two ladder parts negated; `rotated L` is its real
  cast. `rotatedZ_apply` is the entrywise form used by the script: the diagonal
  `∑ⱼ mⱼ mⱼ₊₁` and `-1` for each bond hop.
* `sublatticeSign σ = ∏ᵢ (-1)^(i σᵢ)`, the sign of the sublattice rotation.

## Main results

* `hamiltonianZ_apply_mul_sign`: `(hamiltonianZ L) σ τ · s(σ) s(τ) = (rotatedZ L) σ τ`, `L` even.
* `rotatedZ_symm`, `rotatedZ_offDiag_nonpos`.
* `le_qform_hamiltonianZ`, `le_qform_hamiltonian`: the quadratic-form lower bound.
* `spectrum_ge_of_collatzWielandt`: every eigenvalue of `hamiltonian L` is at least `ℓ`.
-/

open Matrix Finset

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

variable {L : ℕ}

/-! ### The rotated Hamiltonian -/

/-- The sublattice-rotated Heisenberg ring `H' = ∑ⱼ [SᶻⱼSᶻⱼ₊₁ - (S⁺ⱼS⁻ⱼ₊₁ + S⁻ⱼS⁺ⱼ₊₁)/2]` in the
`S^z` basis, an integer matrix. -/
def rotatedZ (L : ℕ) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℤ :=
  ∑ j : Fin L, bondOp j (finRotate L j) twistedExchangeZ

/-- The rotated Hamiltonian `H'` with real entries. -/
def rotated (L : ℕ) (c c' : Fin L → Fin 3) : ℝ := (rotatedZ L c c' : ℝ)

/-- The integer Heisenberg ring in the `S^z` basis, whose complex cast is `hamiltonianZ`. -/
def ringZ (L : ℕ) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℤ :=
  ∑ j : Fin L, bondOp j (finRotate L j) exchangeZ

theorem hamiltonianZ_apply (σ τ : Fin L → Fin 3) : hamiltonianZ L σ τ = (ringZ L σ τ : ℂ) := by
  simp only [hamiltonianZ, ringZ, Matrix.sum_apply, Int.cast_sum]
  refine sum_congr rfl fun j _ ↦ ?_
  rw [← bondOp_map _ _ _ _ Int.cast_zero, map_apply]

/-- An even ring with a site has at least two sites. -/
theorem two_le_of_even (hL : Even L) (j : Fin L) : 2 ≤ L := by
  obtain ⟨k, hk⟩ := hL
  have := j.isLt
  omega

/-- **The rotated Hamiltonian, entry by entry**, as in `cw_certify_spin1.jl`: the diagonal
`∑ⱼ mⱼ mⱼ₊₁`, and `-1` for each bond `(j, j + 1)` and each of its two hops leading from `σ`
to `τ`. -/
theorem rotatedZ_apply (hL : 2 ≤ L) (σ τ : Fin L → Fin 3) :
    rotatedZ L σ τ = ∑ j : Fin L,
      ((if σ = τ then mz (σ j) * mz (σ (finRotate L j)) else 0) -
        (if hopUp j (finRotate L j) σ = some τ then 1 else 0) -
          (if hopUp (finRotate L j) j σ = some τ then 1 else 0)) := by
  simp only [rotatedZ, Matrix.sum_apply]
  exact sum_congr rfl fun j _ ↦ bondOp_twistedExchangeZ_apply (ne_finRotate hL j) σ τ

/-! ### The sublattice sign -/

/-- The sign `∏ᵢ (-1)^(i σᵢ)` of the sublattice rotation: `(-1)^{σᵢ}` on the odd sites. -/
def sublatticeSign (σ : Fin L → Fin 3) : ℤ := ∏ i : Fin L, (-1) ^ (i.val * (σ i).val)

theorem sublatticeSign_mul_self (σ : Fin L → Fin 3) :
    sublatticeSign σ * sublatticeSign σ = 1 := by
  rw [sublatticeSign, ← prod_mul_distrib]
  exact prod_eq_one fun i _ ↦ by rw [← pow_add]; exact Even.neg_one_pow ⟨_, rfl⟩

/-- A hop across a bond whose ends have opposite parity flips the sublattice sign. -/
theorem sublatticeSign_mul_of_hopUp {j k : Fin L} (hjk : j ≠ k) (hodd : Odd (j.val + k.val))
    {σ τ : Fin L → Fin 3} (h : hopUp j k σ = some τ) :
    sublatticeSign σ * sublatticeSign τ = -1 := by
  obtain ⟨hag, h1, h2⟩ := (hopUp_eq_some hjk σ τ).1 h
  rw [sublatticeSign, sublatticeSign, ← prod_mul_distrib]
  rw [prod_eq_mul j k hjk (fun i _ hi ↦ by
      rw [hag i hi.1 hi.2, ← pow_add]; exact Even.neg_one_pow ⟨_, rfl⟩)
    (fun hj ↦ absurd (mem_univ j) hj) (fun hk ↦ absurd (mem_univ k) hk)]
  rw [← pow_add, ← pow_add, ← pow_add]
  refine Odd.neg_one_pow ?_
  have e : (j : ℕ) * (σ j : ℕ) + j * (τ j : ℕ) + (k * (σ k : ℕ) + k * (τ k : ℕ)) =
      2 * (j * (τ j : ℕ) + k * (σ k : ℕ)) + (j + k) := by rw [h1, ← h2]; ring
  rw [e]
  exact (even_two_mul _).add_odd hodd

/-- On an even ring the two ends of a bond have opposite parity. -/
theorem odd_add_finRotate (hL : Even L) (j : Fin L) : Odd (j.val + (finRotate L j).val) := by
  have h := odd_finRotate_iff hL j
  rw [Nat.odd_add, ← Nat.not_odd_iff_even, h, not_not]

/-- **The sublattice rotation, bond by bond**: the sign negates the two ladder parts of the
exchange. -/
theorem bondOp_exchangeZ_mul_sign (hL : Even L) (j : Fin L) (σ τ : Fin L → Fin 3) :
    bondOp j (finRotate L j) exchangeZ σ τ * (sublatticeSign σ * sublatticeSign τ) =
      bondOp j (finRotate L j) twistedExchangeZ σ τ := by
  have hjk := ne_finRotate (two_le_of_even hL j) j
  have hodd := odd_add_finRotate hL j
  rw [bondOp_exchangeZ_apply hjk, bondOp_twistedExchangeZ_apply hjk]
  by_cases hst : σ = τ
  · subst hst
    have h1 := hopUp_ne_self hjk σ
    have h2 := hopUp_ne_self hjk.symm σ
    simp only [h1, h2, ite_false, ite_true, add_zero, sub_zero]
    rw [sublatticeSign_mul_self, mul_one]
  · rw [ite_eq_right hst, zero_add, zero_sub, add_mul]
    have e1 : (if hopUp j (finRotate L j) σ = some τ then (1 : ℤ) else 0) *
        (sublatticeSign σ * sublatticeSign τ) =
          -(if hopUp j (finRotate L j) σ = some τ then 1 else 0) := by
      split_ifs with h
      · rw [sublatticeSign_mul_of_hopUp hjk hodd h, one_mul]
      · simp
    have e2 : (if hopUp (finRotate L j) j σ = some τ then (1 : ℤ) else 0) *
        (sublatticeSign σ * sublatticeSign τ) =
          -(if hopUp (finRotate L j) j σ = some τ then 1 else 0) := by
      split_ifs with h
      · rw [sublatticeSign_mul_of_hopUp hjk.symm (by rwa [add_comm]) h, one_mul]
      · simp
    rw [e1, e2]
    ring

/-- **The sublattice rotation**: `D (hamiltonianZ L) D = rotatedZ L` entrywise, with the
diagonal sign `D = sublatticeSign`, on an even ring. -/
theorem ringZ_apply_mul_sign (hL : Even L) (σ τ : Fin L → Fin 3) :
    ringZ L σ τ * (sublatticeSign σ * sublatticeSign τ) = rotatedZ L σ τ := by
  simp only [ringZ, rotatedZ, Matrix.sum_apply, sum_mul]
  exact sum_congr rfl fun j _ ↦ bondOp_exchangeZ_mul_sign hL j σ τ

/-- The sublattice rotation for the complex matrix `hamiltonianZ L`. -/
theorem hamiltonianZ_apply_mul_sign (hL : Even L) (σ τ : Fin L → Fin 3) :
    hamiltonianZ L σ τ * ((sublatticeSign σ : ℂ) * (sublatticeSign τ : ℂ)) =
      (rotatedZ L σ τ : ℂ) := by
  rw [hamiltonianZ_apply, ← ringZ_apply_mul_sign hL]
  push_cast
  rfl

/-- The inverse direction: `hamiltonianZ L = D (rotatedZ L) D` entrywise. -/
theorem rotatedZ_apply_mul_sign (hL : Even L) (σ τ : Fin L → Fin 3) :
    rotatedZ L σ τ * (sublatticeSign σ * sublatticeSign τ) = ringZ L σ τ := by
  rw [← ringZ_apply_mul_sign hL]
  calc ringZ L σ τ * (sublatticeSign σ * sublatticeSign τ) *
        (sublatticeSign σ * sublatticeSign τ) =
      ringZ L σ τ * ((sublatticeSign σ * sublatticeSign σ) *
        (sublatticeSign τ * sublatticeSign τ)) := by ring
    _ = ringZ L σ τ := by
      rw [sublatticeSign_mul_self, sublatticeSign_mul_self, mul_one, mul_one]

/-! ### Symmetry and sign of the rotated Hamiltonian -/

theorem twistedExchangeZ_symm : ∀ p q, twistedExchangeZ p q = twistedExchangeZ q p := by
  rintro ⟨a, b⟩ ⟨c, d⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
    simp [twistedExchangeZ, mz]

/-- The rotated Hamiltonian is symmetric. -/
theorem rotatedZ_symm (σ τ : Fin L → Fin 3) : rotatedZ L σ τ = rotatedZ L τ σ := by
  simp only [rotatedZ, Matrix.sum_apply]
  refine sum_congr rfl fun j _ ↦ ?_
  simp only [bondOp, of_apply]
  rw [twistedExchangeZ_symm]
  exact if_congr ⟨fun h i a b ↦ (h i a b).symm, fun h i a b ↦ (h i a b).symm⟩ rfl rfl

/-- The off-diagonal entries of the rotated Hamiltonian are nonpositive: each bond contributes
`0`, `-1` or `-2`. -/
theorem rotatedZ_offDiag_nonpos (hL : Even L) {σ τ : Fin L → Fin 3} (hst : σ ≠ τ) :
    rotatedZ L σ τ ≤ 0 := by
  simp only [rotatedZ, Matrix.sum_apply]
  refine sum_nonpos fun j _ ↦ ?_
  rw [bondOp_twistedExchangeZ_apply (ne_finRotate (two_le_of_even hL j) j), ite_eq_right hst]
  split_ifs <;> norm_num

/-! ### The quadratic-form bound -/

/-- **Collatz–Wielandt for the ring in the `S^z` basis**: `ℓ ≤ hamiltonianZ L` as a form. -/
theorem le_qform_hamiltonianZ (hL : Even L) {ℓ : ℝ} (v : (Fin L → Fin 3) → ℝ)
    (hv : ∀ c, 0 < v c) (h : ∀ c, ℓ * v c ≤ ∑ c', rotated L c c' * v c')
    (x : (Fin L → Fin 3) → ℂ) : ℓ * nsq x ≤ qform (hamiltonianZ L) x := by
  have hcw := CollatzWielandt.le_quadratic_complex (H := rotated L)
    (fun i j ↦ by simp only [rotated]; rw [rotatedZ_symm])
    (fun i j hij ↦ by
      simp only [rotated]; exact_mod_cast rotatedZ_offDiag_nonpos hL hij)
    hv h (fun i ↦ (sublatticeSign i : ℂ) * x i)
  have hss : ∀ i : Fin L → Fin 3, (sublatticeSign i : ℂ) * (sublatticeSign i : ℂ) = 1 :=
    fun i ↦ by exact_mod_cast sublatticeSign_mul_self i
  have hn : ∑ i, Complex.normSq ((sublatticeSign i : ℂ) * x i) = nsq x := by
    rw [nsq_eq_sum]
    refine sum_congr rfl fun i _ ↦ ?_
    rw [Complex.sq_norm, Complex.normSq_mul]
    have : Complex.normSq (sublatticeSign i : ℂ) = 1 := by
      have h1 : Complex.normSq (sublatticeSign i : ℂ) =
          (sublatticeSign i : ℝ) * (sublatticeSign i : ℝ) := by
        rw [← Complex.ofReal_intCast, Complex.normSq_ofReal]
      rw [h1]; exact_mod_cast sublatticeSign_mul_self i
    rw [this, one_mul]
  have hq : (∑ i, ∑ j, (rotated L i j : ℂ) *
      (starRingEnd ℂ ((sublatticeSign i : ℂ) * x i)) * ((sublatticeSign j : ℂ) * x j)).re =
        qform (hamiltonianZ L) x := by
    simp only [qform, dotProduct, mulVec, Pi.star_apply, mul_sum]
    congr 1
    refine sum_congr rfl fun i _ ↦ sum_congr rfl fun j _ ↦ ?_
    have hr : (rotated L i j : ℂ) * ((sublatticeSign i : ℂ) * (sublatticeSign j : ℂ)) =
        hamiltonianZ L i j := by
      rw [hamiltonianZ_apply, ← rotatedZ_apply_mul_sign hL, rotated]
      push_cast
      rfl
    rw [← hr, map_mul, map_intCast]
    simp only [RCLike.star_def]
    ring
  rw [hn, hq] at hcw
  exact hcw

/-- **Collatz–Wielandt for the Heisenberg ring**: `ℓ ≤ hamiltonian L` as a form. -/
theorem le_qform_hamiltonian (hL : Even L) {ℓ : ℝ} (v : (Fin L → Fin 3) → ℝ)
    (hv : ∀ c, 0 < v c) (h : ∀ c, ℓ * v c ≤ ∑ c', rotated L c c' * v c')
    (x : (Fin L → Fin 3) → ℂ) : ℓ * nsq x ≤ qform (hamiltonian L) x := by
  have hL1 : L ≠ 1 := fun e ↦ by subst e; exact absurd hL (by decide)
  have hF : szFrame L * (szFrame L)ᴴ = 1 :=
    mul_eq_one_comm.mp (szFrame_conjTranspose_mul_self L)
  have hH : hamiltonian L = szFrame L * hamiltonianZ L * (szFrame L)ᴴ := by
    rw [← conj_hamiltonian hL1]
    simp only [Matrix.mul_assoc]
    rw [hF, Matrix.mul_one, ← Matrix.mul_assoc, hF, Matrix.one_mul]
  rw [hH]
  exact le_qform_conj hF (le_qform_hamiltonianZ hL v hv h) x

/-- **Collatz–Wielandt lower bound on the spectrum of the spin-1 Heisenberg ring.** On an even
ring, an entrywise positive vector `v` with `ℓ v ≤ H' v` entrywise, for the sublattice-rotated
integer matrix `H' = rotated L`, bounds every eigenvalue of `hamiltonian L` from below by `ℓ`. -/
theorem spectrum_ge_of_collatzWielandt (hLe : Even L) {ℓ : ℝ} (v : (Fin L → Fin 3) → ℝ)
    (hv : ∀ c, 0 < v c) (h : ∀ c, ℓ * v c ≤ ∑ c', rotated L c c' * v c') :
    ∀ m, ℓ ≤ CertifiedGaps.SpinOneHeisenberg.spectrum L m := by
  intro m
  have hx := le_qform_hamiltonian hLe v hv h
    (eigU (hamiltonian_isHermitian L) *ᵥ Pi.single m 1)
  rw [qform_eigU, nsq_eigU, nsq_eq_sum] at hx
  simpa [CertifiedGaps.SpinOneHeisenberg.spectrum, Pi.single_apply, apply_ite] using hx

end CertifiedGroundStates.SpinOneHeisenberg
