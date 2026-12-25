/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Ring.Conjugation
public import CertifiedGaps.Local.SpinHalf
public import CertifiedGaps.Local.CellSwap
public import CertifiedGaps.Local.SpinHalfRotation

/-!
# The dimerized spin-one-half XXZ chain

`H_L = ∑ⱼ (1 + δ) h_XXZ(2j, 2j+1) + (1 - δ) h_XXZ(2j+1, 2j+2)` with
`h_XXZ = Sˣ⊗Sˣ + Sʸ⊗Sʸ + Δ Sᶻ⊗Sᶻ` on a periodic ring of `2L` spins (`L` strong two-spin cells),
for `Δ ≥ 0` and `δ ≤ 1`.

Rotating the second spin of every cell by `e^{iπ Sʸ}` (`cellRot = 1 ⊗ rot`) maps every XXZ bond
to `-(Sˣ⊗Sˣ + (iSʸ)⊗(iSʸ) + Δ Sᶻ⊗Sᶻ)`. In this rotated frame (`model Δ δ`), the chain is a
reflection-positive ring of cells with internal reflection `cellSwap` (`F`):
* bond factors `C_α = √((1 - δ) w_α) (1 ⊗ P_α)` with `w = ![1, 1, Δ]`;
* on-site term `o = -(1 + δ) ∑_α w_α (P_α ⊗ P_α)`, which commutes with `cellSwap`.

For `0 ≤ Δ` and `δ ≤ 1`, `physicalHamiltonian Δ δ L` is unitarily equivalent to
`(model Δ δ).hamiltonian L` (`physicalHamiltonian_eq`), so the two have the same spectrum
(`physicalSpectrum_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.DimerizedXXZ

open CertifiedGaps CertifiedGaps.SpinHalf

/-- XXZ anisotropy weights `(1, 1, Δ)` for `(Sˣ, Sʸ, Sᶻ)`. -/
def xxzWeight (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Δ]

/-- Each XXZ weight is nonnegative when `0 ≤ Δ`. -/
theorem xxzWeight_nonneg {Δ : ℝ} (hΔ : 0 ≤ Δ) (α : Fin 3) : 0 ≤ xxzWeight Δ α := by
  fin_cases α <;> simp [xxzWeight, hΔ]

/-- `cellSwap` conjugates a weighted sum `∑_α w_α (A_α ⊗ A_α)` to itself. -/
theorem cellSwap_conj_weighted (w : Fin 3 → ℝ) (A : Fin 3 → Matrix (Fin 2) (Fin 2) ℝ) :
    cellSwap * (∑ α, w α • (A α ⊗ₖ A α)) * cellSwap = ∑ α, w α • (A α ⊗ₖ A α) := by
  rw [Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]

/-- The rotated dimerized XXZ chain as a reflection-positive ring of strong pairs. -/
noncomputable def model (Δ δ : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 3) where
  C α := Real.sqrt ((1 - δ) * xxzWeight Δ α) • (1 ⊗ₖ P α)
  o := -(1 + δ) • ∑ α, xxzWeight Δ α • (P α ⊗ₖ P α)
  C_symm α := transpose_smul_eq_or _ (transpose_kronecker_eq_or (.inl transpose_one) (P_symm α))
  o_symm := by
    rw [transpose_smul, transpose_sum]
    congr 1
    refine Finset.sum_congr rfl fun α _ ↦ ?_
    rw [transpose_smul, ← kroneckerMap_transpose]
    rcases P_symm α with h | h <;> rw [h]
    congr 1; ext; simp [kroneckerMap_apply]
  refl := cellSwap
  refl_symm := cellSwap_transpose
  refl_sq := cellSwap_mul_cellSwap
  refl_o := by
    rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_conj_weighted]

/-- The physical dimerized XXZ chain as a ring of strong two-spin cells. -/
noncomputable def physicalHamiltonian (Δ δ : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, ∑ α, bondOp j (finRotate L j)
      ((((1 - δ) * xxzWeight Δ α : ℝ) : ℂ) • ((1 ⊗ₖ spinHalf α) ⊗ₖ (spinHalf α ⊗ₖ 1))) +
    ∑ j : Fin L, siteOp j
      (((1 + δ : ℝ) : ℂ) • ∑ α, ((xxzWeight Δ α : ℝ) : ℂ) • (spinHalf α ⊗ₖ spinHalf α))

/-- The physical dimerized XXZ Hamiltonian is Hermitian. -/
theorem physicalHamiltonian_isHermitian (Δ δ : ℝ) (L : ℕ) :
    (physicalHamiltonian Δ δ L).IsHermitian := by
  have hS := spinHalf_isHermitian
  have hreal : ∀ r : ℝ, star (r : ℂ) = r := fun r ↦ Complex.conj_ofReal r
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (_ • _)ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, conjTranspose_kronecker,
      conjTranspose_kronecker, (hS α).eq, conjTranspose_one, hreal]
  · change (_ • _)ᴴ = _
    rw [conjTranspose_smul, conjTranspose_sum, hreal]
    simp only [conjTranspose_smul, conjTranspose_kronecker, (hS _).eq, hreal]

/-- The spectrum of the physical dimerized XXZ chain with multiplicity. -/
noncomputable def physicalSpectrum (Δ δ : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian Δ δ L).eigenvalues

/-- `e^{iπ Sʸ}` on the second spin of a cell. -/
def cellRot : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := 1 ⊗ₖ rot

/-- `cellRot` is unitary. -/
theorem cellRot_mul_conjTranspose : cellRot * cellRotᴴ = 1 := by
  rw [cellRot, conjTranspose_kronecker, ← mul_kronecker_mul, conjTranspose_one, Matrix.mul_one,
    rot_mul_conjTranspose, one_kronecker_one]

/-- `cellRot` acts on the second spin of a cell. -/
theorem cellRot_conj (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    cellRot * (A ⊗ₖ B) * cellRotᴴ = A ⊗ₖ (rot * B * rotᴴ) := by
  rw [cellRot, kronecker_conj, Matrix.one_mul, conjTranspose_one, Matrix.mul_one]

/-- The bond factors of `model Δ δ` as complex matrices. -/
theorem Cc_eq (Δ δ : ℝ) (α : Fin 3) :
    (model Δ δ).Cc α = ((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ) • (1 ⊗ₖ Pc α) := by
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases h : a = c' <;> simp [RPRing.Cc, model, Pc, kroneckerMap_apply, Matrix.one_apply, h]

/-- The reflected bond factors of `model Δ δ` as complex matrices. -/
theorem Dc_eq (Δ δ : ℝ) (α : Fin 3) :
    (model Δ δ).Dc α = ((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ) • (Pc α ⊗ₖ 1) := by
  have h : (model Δ δ).Dc α =
      Complex.ofRealHom.mapMatrix ((model Δ δ).refl * (model Δ δ).C α * (model Δ δ).refl) := by
    rw [map_mul, map_mul]; rfl
  rw [h]
  change Complex.ofRealHom.mapMatrix
    (cellSwap * (Real.sqrt ((1 - δ) * xxzWeight Δ α) • (1 ⊗ₖ P α)) * cellSwap) = _
  rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]
  ext ⟨a, b⟩ ⟨c', e⟩
  by_cases h : b = e <;> simp [Pc, kroneckerMap_apply, Matrix.one_apply, h]

/-- The on-site term of `model Δ δ` as a complex matrix. -/
theorem oc_eq (Δ δ : ℝ) :
    (model Δ δ).oc =
      ((-(1 + δ) : ℝ) : ℂ) • ∑ α, ((xxzWeight Δ α : ℝ) : ℂ) • (Pc α ⊗ₖ Pc α) := by
  ext ⟨a, b⟩ ⟨c', e⟩
  simp [RPRing.oc, model, Pc, kroneckerMap_apply, Matrix.sum_apply, Finset.mul_sum]

/-- For `0 ≤ Δ` and `δ ≤ 1`, the physical dimerized XXZ chain is `model Δ δ` conjugated by
`e^{iπ Sʸ}` on the second spin of every cell. -/
theorem physicalHamiltonian_eq {Δ δ : ℝ} (hΔ : 0 ≤ Δ) (hδ : δ ≤ 1) {L : ℕ} (hL : 2 ≤ L) :
    physicalHamiltonian Δ δ L = piTensor (fun _ : Fin L ↦ cellRot) * (model Δ δ).hamiltonian L *
      piTensor (fun _ ↦ cellRotᴴ) := by
  rw [(model Δ δ).conj_hamiltonian _ (fun _ ↦ cellRot_mul_conjTranspose) (by omega),
    physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    have ha :
        ((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ) *
          ((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ) =
        (((1 - δ) * xxzWeight Δ α : ℝ) : ℂ) := by
      rw [← Complex.ofReal_mul,
        Real.mul_self_sqrt (mul_nonneg (by linarith) (xxzWeight_nonneg hΔ α))]
    rw [Cc_eq, Dc_eq]
    congr 1
    rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, cellRot_conj,
      cellRot_conj, rot_conj_Pc, Matrix.mul_one, rot_mul_conjTranspose, Pc_eq]
    simp only [smul_kronecker, kronecker_smul, smul_smul, ← neg_smul]
    congr 1
    linear_combination
      -(((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ) *
        ((Real.sqrt ((1 - δ) * xxzWeight Δ α) : ℝ) : ℂ)) * neg_s_mul_c_sq α - ha
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [oc_eq]
    congr 1
    rw [Matrix.mul_smul, Matrix.smul_mul, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum,
      Finset.smul_sum]
    refine Finset.sum_congr rfl fun α _ ↦ ?_
    rw [Matrix.mul_smul, Matrix.smul_mul, cellRot_conj, rot_conj_Pc, Pc_eq]
    simp only [smul_kronecker, kronecker_smul, smul_smul]
    congr 1
    push_cast
    linear_combination (-(1 + δ : ℂ)) * ((xxzWeight Δ α : ℝ) : ℂ) * neg_s_mul_c_sq α

/-- For `0 ≤ Δ` and `δ ≤ 1`, the physical and rotated dimerized XXZ chains have the same
spectrum. -/
theorem physicalSpectrum_eq {Δ δ : ℝ} (hΔ : 0 ≤ Δ) (hδ : δ ≤ 1) {L : ℕ} (hL : 2 ≤ L) :
    physicalSpectrum Δ δ L = (model Δ δ).spectrum L :=
  (model Δ δ).eigenvalues_eq_spectrum _ (fun _ ↦ cellRot_mul_conjTranspose) _
    (physicalHamiltonian_eq hΔ hδ hL)

end Leaderboard.Models.DimerizedXXZ
