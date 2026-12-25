/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Models.HeisenbergLadderPhysical

/-!
# The two-leg spin-1/2 Heisenberg ladder in a checkerboard staggered field

`physicalHamiltonian J⊥ h L` is the periodic two-leg spin-1/2 Heisenberg ladder on `L` rungs
(`2L` spins) with a checkerboard staggered Néel field `h`:

`H_L = ∑_{legs} Sᵢ · Sⱼ + J⊥ ∑_{rungs} Sᵢ · Sⱼ + h ∑_j (-1)^j (Sᶻ_{1,j} - Sᶻ_{2,j})`.

On an even ring of rungs, conjugating by the checkerboard sublattice rotation
`U = ∏_{i ∈ B} e^{iπSʸᵢ}` (`HeisenbergLadder.rungRot`) maps `model J⊥ h` (a reflection-positive
ring of rungs with uniform real diagonal field `+h (Sᶻ ⊗ 1 + 1 ⊗ Sᶻ)`) unitarily onto
`physicalHamiltonian J⊥ h L` (`physicalHamiltonian_eq`, `physicalSpectrum_eq`).

## Main results

* `Leaderboard.Models.HeisenbergLadderStaggeredField.model`: the checkerboard-rotated ladder as
  an `RPRing`.
* `Leaderboard.Models.HeisenbergLadderStaggeredField.physicalSpectrum`: the eigenvalues of the
  physical staggered-field ladder with multiplicity.
* `Leaderboard.Models.HeisenbergLadderStaggeredField.physicalSpectrum_eq`: on an even ring,
  `physicalSpectrum J⊥ h L` equals `(model J⊥ h).spectrum L`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.HeisenbergLadderStaggeredField

open CertifiedGaps CertifiedGaps.SpinHalf CertifiedGaps.HeisenbergLadder

/-- The uniform rung `Sᶻ` operator `Sᶻ ⊗ 1 + 1 ⊗ Sᶻ` in real form. -/
noncomputable def rungSzSum : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ :=
  P 2 ⊗ₖ 1 + 1 ⊗ₖ P 2

/-- The staggered rung `Sᶻ` operator `Sᶻ ⊗ 1 - 1 ⊗ Sᶻ` in complex form. -/
noncomputable def rungSzDiffC : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  spinHalf 2 ⊗ₖ 1 - 1 ⊗ₖ spinHalf 2

theorem rungSzSum_transpose : rungSzSumᵀ = rungSzSum := by
  unfold rungSzSum
  rw [transpose_add, ← kroneckerMap_transpose, ← kroneckerMap_transpose, transpose_one]
  rcases P_symm 2 with h | h
  · rw [h]
  · exfalso
    have h0 := congrFun (congrFun h 0) 0
    simp [P] at h0
    norm_num at h0

/-- The checkerboard-rotated two-leg Heisenberg ladder with rung coupling `J⊥` and uniform field
`h`, as a reflection-positive ring of rungs. -/
noncomputable def model (Jperp h : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2 × Fin 3) where
  C := fun α ↦ if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2
  o := -Jperp • rungExchange + h • rungSzSum
  C_symm α := by
    split_ifs
    · exact transpose_kronecker_eq_or (P_symm _) (.inl transpose_one)
    · exact transpose_kronecker_eq_or (.inl transpose_one) (P_symm _)
  o_symm := by
    rw [transpose_add, transpose_smul, transpose_smul, rungExchange,
      transpose_sum_kronecker_self P P_symm, rungSzSum_transpose]

/-- The physical two-leg spin-1/2 Heisenberg ladder in a checkerboard staggered Néel field `h`
on a periodic ring of `L` rungs. -/
noncomputable def physicalHamiltonian (Jperp h : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, ∑ α : Fin 2 × Fin 3, bondOp j (finRotate L j) (legS α ⊗ₖ legS α) +
    ∑ j : Fin L, siteOp j
      ((Jperp : ℂ) • (∑ k : Fin 3, spinHalf k ⊗ₖ spinHalf k) +
        (((-1 : ℝ) ^ (j : ℕ) * h : ℝ) : ℂ) • rungSzDiffC)

/-- `rungSzDiffC` is Hermitian. -/
theorem rungSzDiffC_isHermitian : rungSzDiffC.IsHermitian := by
  change (spinHalf 2 ⊗ₖ 1 - 1 ⊗ₖ spinHalf 2)ᴴ = spinHalf 2 ⊗ₖ 1 - 1 ⊗ₖ spinHalf 2
  rw [conjTranspose_sub, conjTranspose_kronecker, conjTranspose_kronecker,
    (spinHalf_isHermitian 2).eq, conjTranspose_one]

/-- The physical staggered-field two-leg ladder is Hermitian. -/
theorem physicalHamiltonian_isHermitian (Jperp h : ℝ) (L : ℕ) :
    (physicalHamiltonian Jperp h L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (legS α ⊗ₖ legS α)ᴴ = _
    rw [conjTranspose_kronecker, (legS_isHermitian α).eq]
  · change (_ + _)ᴴ = _
    rw [conjTranspose_add, conjTranspose_smul, conjTranspose_smul, conjTranspose_sum,
      Complex.star_def, Complex.conj_ofReal, Complex.conj_ofReal, rungSzDiffC_isHermitian.eq]
    simp only [conjTranspose_kronecker, (spinHalf_isHermitian _).eq]

/-- The spectrum of the physical staggered-field two-leg ladder with multiplicity. -/
noncomputable def physicalSpectrum (Jperp h : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian Jperp h L).eigenvalues

/-- The bond factors of `model Jperp h` match `HeisenbergLadder.model Jperp`. -/
theorem Cc_eq (Jperp h : ℝ) (α : Fin 2 × Fin 3) :
    (model Jperp h).Cc α = c α.2 • legS α :=
  HeisenbergLadder.Cc_eq Jperp α

/-- The complex on-site term of `model Jperp h`. -/
theorem oc_eq (Jperp h : ℝ) :
    (model Jperp h).oc =
      ((-Jperp : ℝ) : ℂ) • (∑ k : Fin 3, Pc k ⊗ₖ Pc k) +
        (h : ℂ) • (spinHalf 2 ⊗ₖ 1 + 1 ⊗ₖ spinHalf 2) := by
  have hP2 : Pc 2 = spinHalf 2 := by rw [Pc_eq]; simp [c]
  rw [← hP2]
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases hbe : b = e <;> by_cases hac : a = c' <;>
    simp [RPRing.oc, model, rungExchange, rungSzSum, Pc, kroneckerMap_apply,
      Matrix.sum_apply, Finset.mul_sum, Matrix.one_apply, hbe, hac]

/-- Conjugating `Sᶻ ⊗ 1 + 1 ⊗ Sᶻ` by `rungRot L j` gives `(-1)^j (Sᶻ ⊗ 1 - 1 ⊗ Sᶻ)`. -/
theorem conj_rungSzSum (L : ℕ) (j : Fin L) :
    rungRot L j * (spinHalf 2 ⊗ₖ 1 + 1 ⊗ₖ spinHalf 2) * (rungRot L j)ᴴ =
      (((-1 : ℝ) ^ (j : ℕ) : ℝ) : ℂ) • rungSzDiffC := by
  rw [Matrix.mul_add, Matrix.add_mul]
  unfold rungRot rungSzDiffC
  by_cases hj : Odd (j : ℕ)
  · simp only [hj, ite_true, kronecker_conj, rot_conj_spinHalf, Matrix.one_mul, Matrix.mul_one,
      conjTranspose_one, rot_mul_conjTranspose, smul_kronecker]
    have hs2 : s 2 = -1 := rfl
    rw [hs2, Odd.neg_one_pow hj]
    ext p q
    simp [sub_eq_add_neg, add_comm]
  · simp only [hj, ite_false, kronecker_conj, rot_conj_spinHalf, Matrix.one_mul, Matrix.mul_one,
      conjTranspose_one, rot_mul_conjTranspose, kronecker_smul]
    have hs2 : s 2 = -1 := rfl
    have hev : Even (j : ℕ) := Nat.not_odd_iff_even.mp hj
    rw [hs2, Even.neg_one_pow hev]
    ext p q
    simp [sub_eq_add_neg]

/-- **Checkerboard sublattice rotation.** On an even ring of `L` rungs, the physical two-leg
Heisenberg ladder in a checkerboard staggered field equals `model Jperp h` conjugated by
`HeisenbergLadder.rungRot L`. -/
theorem physicalHamiltonian_eq (Jperp h : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian Jperp h L =
      piTensor (rungRot L) * (model Jperp h).hamiltonian L *
        piTensor (fun i ↦ (rungRot L i)ᴴ) := by
  rw [(model Jperp h).conj_hamiltonian _ (rungRot_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    rw [(model Jperp h).Dc_eq_of_refl rfl, Cc_eq, conj_legS, conj_legS]
    congr 1
    rw [smul_kronecker, kronecker_smul, smul_smul, ← neg_smul]
    have h1 : -(sign L j α * c α.2 * (sign L (finRotate L j) α * c α.2)) = 1 := by
      linear_combination (-(c α.2 ^ 2)) * sign_mul_sign hL j α + neg_s_mul_c_sq α.2
    rw [h1, one_smul]
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [oc_eq, Matrix.mul_add, Matrix.add_mul]
    congr 1
    congr 1
    · rw [Matrix.mul_smul, Matrix.smul_mul, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum,
        Finset.smul_sum]
      refine Finset.sum_congr rfl fun k _ ↦ ?_
      have hk : rungRot L j * (Pc k ⊗ₖ Pc k) * (rungRot L j)ᴴ = s k • (Pc k ⊗ₖ Pc k) := by
        unfold rungRot
        split_ifs <;> rw [kronecker_conj, rot_conj_Pc] <;>
          simp [smul_kronecker, kronecker_smul]
      rw [hk, Pc_eq]
      simp only [smul_kronecker, kronecker_smul, smul_smul]
      congr 1
      push_cast
      linear_combination (-(Jperp : ℂ)) * neg_s_mul_c_sq k
    · rw [Matrix.mul_smul, Matrix.smul_mul, conj_rungSzSum, smul_smul]
      congr 1
      push_cast
      ring

/-- On an even ring, the physical and checkerboard-rotated staggered-field ladders have the exact
same spectrum. -/
theorem physicalSpectrum_eq (Jperp h : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum Jperp h L = (model Jperp h).spectrum L :=
  (model Jperp h).eigenvalues_eq_spectrum _ (rungRot_mul_conjTranspose L) _
    (physicalHamiltonian_eq Jperp h hL)

end Leaderboard.Models.HeisenbergLadderStaggeredField
