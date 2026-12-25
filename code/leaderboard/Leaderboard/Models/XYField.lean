/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.Pauli

/-!
# The XY chain in a field

`H_L = ∑ⱼ (J_x XⱼXⱼ₊₁ + J_y YⱼYⱼ₊₁) - h ∑ⱼ Zⱼ` (Pauli matrices) on a periodic ring of `L` sites,
for `J_x ≤ 0 ≤ J_y`, the sign pattern certified in `code/models/xy_field`. With the real
antisymmetric generator `iY = !![0, 1; -1, 0]`, `(iY) ⊗ (iY) = -Y ⊗ Y`, so the bond is
`-h_bond = (-J_x) X ⊗ X + J_y (iY) ⊗ (iY)`: a reflection-positive ring (`model Jx Jy h`) with the
bond factors `√(-J_x) X` (symmetric) and `√J_y iY` (antisymmetric) and the real on-site term
`-h Z`. No basis change is needed. `bondMatrix_eq` checks that the bond is the physical one.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.XYField

open CertifiedGaps

/-- The real antisymmetric generator `iY` of the Pauli matrix `Y`. -/
def pauliIY : Matrix (Fin 2) (Fin 2) ℝ := !![0, 1; -1, 0]

/-- `iY` is antisymmetric. -/
theorem pauliIY_transpose : pauliIYᵀ = -pauliIY := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [pauliIY]

/-- The XY chain in the field `h`, for `J_x ≤ 0 ≤ J_y`, as a reflection-positive ring. -/
noncomputable def model (Jx Jy h : ℝ) : RPRing (Fin 2) (Fin 2) where
  C := ![√(-Jx) • pauliX, √Jy • pauliIY]
  o := -h • pauliZ
  C_symm α := by
    fin_cases α
    · left; simp [transpose_smul, pauliX_transpose]
    · right; simp [transpose_smul, pauliIY_transpose]
  o_symm := by simp [transpose_smul, pauliZ_transpose]

/-- The Pauli matrix `X` as a complex matrix. -/
def X : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]

/-- The Pauli matrix `Y`. -/
def Y : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]

/-- The Pauli matrix `Z` as a complex matrix. -/
def Z : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

/-- The generator `iY` as a complex matrix. -/
def IY : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; -1, 0]

/-- `(iY) ⊗ (iY) = -Y ⊗ Y`. -/
theorem IY_kronecker_IY : IY ⊗ₖ IY = -(Y ⊗ₖ Y) := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [IY, Y, kroneckerMap_apply]

/-- For `J_x ≤ 0 ≤ J_y` the bond of `model Jx Jy h` is `J_x X ⊗ X + J_y Y ⊗ Y`. -/
theorem bondMatrix_eq {Jx Jy : ℝ} (h : ℝ) (hx : Jx ≤ 0) (hy : 0 ≤ Jy) :
    (model Jx Jy h).bondMatrix = (Jx : ℂ) • (X ⊗ₖ X) + (Jy : ℂ) • (Y ⊗ₖ Y) := by
  have hx' : ((√(-Jx) : ℝ) : ℂ) * (√(-Jx) : ℝ) = -(Jx : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (neg_nonneg.mpr hx)]; push_cast; ring
  have hy' : ((√Jy : ℝ) : ℂ) * (√Jy : ℝ) = (Jy : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt hy]
  have h0 : (model Jx Jy h).Cc 0 = ((√(-Jx) : ℝ) : ℂ) • X := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [RPRing.Cc, model, pauliX, X]
  have h1 : (model Jx Jy h).Cc 1 = ((√Jy : ℝ) : ℂ) • IY := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [RPRing.Cc, model, pauliIY, IY]
  rw [RPRing.bondMatrix, Fin.sum_univ_two, RPRing.Dc_eq_of_refl _ rfl,
    RPRing.Dc_eq_of_refl _ rfl, h0, h1, smul_kronecker, kronecker_smul, smul_kronecker,
    kronecker_smul, smul_smul, smul_smul, hx', hy', IY_kronecker_IY]
  simp only [neg_smul, smul_neg, neg_add, neg_neg]

/-- The on-site term of `model Jx Jy h` is `-h Z`. -/
theorem oc_eq (Jx Jy h : ℝ) : (model Jx Jy h).oc = -(h : ℂ) • Z := by
  ext a b
  fin_cases a <;> fin_cases b <;> simp [RPRing.oc, model, pauliZ, Z]

end Leaderboard.Models.XYField
