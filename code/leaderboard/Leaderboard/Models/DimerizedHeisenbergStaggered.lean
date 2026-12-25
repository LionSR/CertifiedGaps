/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Models.DimerizedHeisenbergPhysical

/-!
# The dimerized spin-½ Heisenberg chain in a staggered field

The periodic dimerized spin-½ antiferromagnetic Heisenberg chain in a staggered longitudinal
magnetic field on `L` two-spin cells (`2L` spins):

`H_L = ∑ⱼ [(1 + δ) S₂ⱼ · S₂ⱼ₊₁ + (1 - δ) S₂ⱼ₊₁ · S₂ⱼ₊₂ - h (S₂ⱼᶻ - S₂ⱼ₊₁ᶻ)]`.

Conjugating the second spin of every cell by `rot = e^{iπSʸ}` via `cellRot = 1 ⊗ₖ rot` (reused
from `CertifiedGaps.DimerizedHeisenberg`) turns `-h (S₁ᶻ - S₂ᶻ)` into `-h (S₁ᶻ + S₂ᶻ)`, which is
real symmetric and commutes with `cellSwap`. Thus `model δ h` is an `RPRing` with `refl := cellSwap`
and the exact same bond factors `C α = √(1 - δ) • (1 ⊗ₖ P α)` as `DimerizedHeisenberg.model δ`,
and `physicalSpectrum_eq` proves `physicalSpectrum δ h L = (model δ h).spectrum L` for all
`δ ≤ 1`, `h ∈ ℝ`, and `L ≥ 2`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.DimerizedHeisenbergStaggered

open CertifiedGaps CertifiedGaps.SpinHalf CertifiedGaps.DimerizedHeisenberg

private theorem P2_transpose : (P 2)ᵀ = P 2 := by
  ext i j; fin_cases i <;> fin_cases j <;> norm_num [P]

/-- Rotated on-site staggered field operator `S₁ᶻ + S₂ᶻ = P₂ ⊗ 1 + 1 ⊗ P₂` (symmetric under
`cellSwap`). -/
noncomputable def rotField : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ :=
  P 2 ⊗ₖ 1 + 1 ⊗ₖ P 2

theorem rotField_transpose : rotFieldᵀ = rotField := by
  rw [rotField, transpose_add, ← kroneckerMap_transpose, ← kroneckerMap_transpose, P2_transpose,
    transpose_one]

theorem cellSwap_conj_rotField : cellSwap * rotField * cellSwap = rotField := by
  rw [rotField, Matrix.mul_add, Matrix.add_mul, cellSwap_mul_kronecker_mul_cellSwap,
    cellSwap_mul_kronecker_mul_cellSwap, add_comm]

/-- The rotated dimerized spin-½ Heisenberg chain in a staggered field as a reflection-positive
ring of two-spin cells (`refl = cellSwap`). -/
noncomputable def model (δ h : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 3) where
  C α := Real.sqrt (1 - δ) • (1 ⊗ₖ P α)
  o := -(1 + δ) • (∑ α, P α ⊗ₖ P α) - h • rotField
  C_symm α :=
    transpose_smul_eq_or _ (transpose_kronecker_eq_or (.inl transpose_one) (P_symm α))
  o_symm := by
    rw [transpose_sub, transpose_smul, transpose_sum_kronecker_self P P_symm,
      transpose_smul, rotField_transpose]
  refl := cellSwap
  refl_symm := cellSwap_transpose
  refl_sq := cellSwap_mul_cellSwap
  refl_o := by
    rw [Matrix.mul_sub, Matrix.sub_mul, cellSwap_conj_smul_sum_kronecker_self,
      Matrix.mul_smul, Matrix.smul_mul, cellSwap_conj_rotField]

/-- The physical dimerized spin-½ Heisenberg chain in a staggered field on `L` two-spin cells
(`2L` spins). -/
noncomputable def physicalHamiltonian (δ h : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, ∑ α, bondOp j (finRotate L j)
      (((1 - δ : ℝ) : ℂ) • ((1 ⊗ₖ spinHalf α) ⊗ₖ (spinHalf α ⊗ₖ 1))) +
    ∑ j : Fin L, siteOp j
      (((1 + δ : ℝ) : ℂ) • (∑ α, spinHalf α ⊗ₖ spinHalf α) -
        (h : ℂ) • (spinHalf 2 ⊗ₖ 1 - 1 ⊗ₖ spinHalf 2))

/-- The physical dimerized chain in a staggered field is Hermitian. -/
theorem physicalHamiltonian_isHermitian (δ h : ℝ) (L : ℕ) :
    (physicalHamiltonian δ h L).IsHermitian := by
  have hS := spinHalf_isHermitian
  have hreal : ∀ r : ℝ, star (r : ℂ) = r := fun r ↦ Complex.conj_ofReal r
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (_ • _)ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, conjTranspose_kronecker,
      conjTranspose_kronecker, (hS α).eq, conjTranspose_one, hreal]
  · change (_ - _)ᴴ = _
    rw [conjTranspose_sub, conjTranspose_smul, conjTranspose_sum, conjTranspose_smul,
      conjTranspose_sub, conjTranspose_kronecker, conjTranspose_kronecker,
      conjTranspose_one, (hS 2).eq, hreal, hreal]
    simp only [conjTranspose_kronecker, (hS _).eq]

/-- The spectrum of the physical dimerized spin-½ Heisenberg chain in a staggered field with
multiplicity. -/
noncomputable def physicalSpectrum (δ h : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian δ h L).eigenvalues

private theorem Cc_eq' (δ h : ℝ) (α : Fin 3) :
    (model δ h).Cc α = ((Real.sqrt (1 - δ) : ℝ) : ℂ) • (1 ⊗ₖ Pc α) := by
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases h1 : a = c' <;> simp [RPRing.Cc, model, Pc, kroneckerMap_apply, Matrix.one_apply, h1]

private theorem Dc_eq' (δ h : ℝ) (α : Fin 3) :
    (model δ h).Dc α = ((Real.sqrt (1 - δ) : ℝ) : ℂ) • (Pc α ⊗ₖ 1) := by
  have hmap : (model δ h).Dc α =
      Complex.ofRealHom.mapMatrix ((model δ h).refl * (model δ h).C α * (model δ h).refl) := by
    rw [map_mul, map_mul]; rfl
  rw [hmap]
  change Complex.ofRealHom.mapMatrix
    (cellSwap * (Real.sqrt (1 - δ) • (1 ⊗ₖ P α)) * cellSwap) = _
  rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases h1 : b = e <;> simp [Pc, kroneckerMap_apply, Matrix.one_apply, h1]

private theorem oc_eq' (δ h : ℝ) :
    (model δ h).oc =
      ((-(1 + δ) : ℝ) : ℂ) • (∑ α, Pc α ⊗ₖ Pc α) -
        (h : ℂ) • (Pc 2 ⊗ₖ 1 + 1 ⊗ₖ Pc 2) := by
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases hac : a = c' <;> by_cases hbe : b = e <;>
    simp [RPRing.oc, model, rotField, Pc, kroneckerMap_apply, Matrix.one_apply,
      Matrix.sum_apply, Finset.mul_sum, hac, hbe]

/-- For every `δ ≤ 1`, `h ∈ ℝ`, and `L ≥ 2`, the physical dimerized chain in a staggered field is
unitarily conjugate to `model δ h` via `cellRot = 1 ⊗ₖ rot` on every cell. -/
theorem physicalHamiltonian_eq {δ : ℝ} (hδ : δ ≤ 1) (h : ℝ) {L : ℕ} (hL : 2 ≤ L) :
    physicalHamiltonian δ h L =
      piTensor (fun _ : Fin L ↦ cellRot) * (model δ h).hamiltonian L *
        piTensor (fun _ ↦ cellRotᴴ) := by
  have ha : ((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((Real.sqrt (1 - δ) : ℝ) : ℂ) =
      ((1 - δ : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  rw [(model δ h).conj_hamiltonian _ (fun _ ↦ cellRot_mul_conjTranspose) (by omega),
    physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    rw [Cc_eq', Dc_eq']
    congr 1
    rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, cellRot_conj,
      cellRot_conj, rot_conj_Pc, Matrix.mul_one, rot_mul_conjTranspose, Pc_eq]
    simp only [smul_kronecker, kronecker_smul, smul_smul, ← neg_smul]
    congr 1
    linear_combination
      -(((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((Real.sqrt (1 - δ) : ℝ) : ℂ)) * neg_s_mul_c_sq α - ha
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [oc_eq']
    congr 1
    rw [Matrix.mul_sub, Matrix.sub_mul]
    congr 1
    · rw [Matrix.mul_smul, Matrix.smul_mul, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum,
        Finset.smul_sum]
      refine Finset.sum_congr rfl fun α _ ↦ ?_
      rw [cellRot_conj, rot_conj_Pc, Pc_eq]
      simp only [smul_kronecker, kronecker_smul, smul_smul]
      congr 1
      push_cast
      linear_combination (-(1 + δ : ℂ)) * neg_s_mul_c_sq α
    · rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.add_mul,
        cellRot_conj, cellRot_conj, Matrix.mul_one, rot_mul_conjTranspose, rot_conj_Pc]
      have hs2 : s 2 = -1 := rfl
      have hc2 : c 2 = 1 := rfl
      rw [hs2, Pc_eq, hc2, one_smul, kronecker_smul, neg_one_smul, ← sub_eq_add_neg]

/-- For every `δ ≤ 1`, `h ∈ ℝ`, and `L ≥ 2`, the physical and rotated dimerized staggered-field
chains have the exact same spectrum. -/
theorem physicalSpectrum_eq {δ : ℝ} (hδ : δ ≤ 1) (h : ℝ) {L : ℕ} (hL : 2 ≤ L) :
    physicalSpectrum δ h L = (model δ h).spectrum L :=
  (model δ h).eigenvalues_eq_spectrum _ (fun _ ↦ cellRot_mul_conjTranspose) _
    (physicalHamiltonian_eq hδ h hL)

end Leaderboard.Models.DimerizedHeisenbergStaggered
