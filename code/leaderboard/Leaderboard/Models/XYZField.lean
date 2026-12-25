/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.Pauli

/-!
# The spin-one-half XYZ chain in a magnetic field

`H_L = ∑ⱼ (Jₓ Xⱼ Xⱼ₊₁ + Jᵧ Yⱼ Yⱼ₊₁ + J_z Zⱼ Zⱼ₊₁) - h ∑ⱼ Zⱼ` in Pauli normalization on a
periodic ring of `L` spin-1/2 sites, in the reflection-positive sign sector `Jₓ ≤ 0`, `Jᵧ ≥ 0`,
`J_z ≤ 0`, `h > 0`.

In the physical `Z` basis, `Y ⊗ Y = -(iY) ⊗ (iY)` with `iY` real and antisymmetric, so the bond is
`-h_bond = (-Jₓ) X ⊗ X + Jᵧ (iY) ⊗ (iY) + (-J_z) Z ⊗ Z` and the on-site term `o = -h Z` is real
and symmetric. No basis change or internal cell reflection (`refl = 1`) is needed.

Setting `J_z = 0` recovers the free-fermion XY chain in a field; turning on `J_z < 0` with
`|Jₓ| ≠ Jᵧ` gives a genuinely interacting, non-U(1) XYZ chain.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.XYZField

open CertifiedGaps

/-- The real antisymmetric matrix `iY = !![0, 1; -1, 0]`. -/
def pauliIY : Matrix (Fin 2) (Fin 2) ℝ := !![0, 1; -1, 0]

/-- `iY` is antisymmetric. -/
theorem pauliIY_transpose : pauliIYᵀ = -pauliIY := by
  ext i j; fin_cases i <;> fin_cases j <;> norm_num [pauliIY]

/-- Complex Pauli matrix `X`. -/
def pauliXc : Matrix (Fin 2) (Fin 2) ℂ := pauliX.map (↑)

/-- Complex Pauli matrix `Y = !![0, -i; i, 0]`. -/
def pauliYc : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]

/-- Complex Pauli matrix `Z`. -/
def pauliZc : Matrix (Fin 2) (Fin 2) ℂ := pauliZ.map (↑)

/-- The spin-1/2 XYZ chain in a uniform longitudinal magnetic field as a reflection-positive ring.
Valid physically for `Jx ≤ 0`, `0 ≤ Jy`, `Jz ≤ 0` (see `bondMatrix_eq` and `oc_eq`). -/
noncomputable def model (Jx Jy Jz h : ℝ) : RPRing (Fin 2) (Fin 3) where
  C := ![√(-Jx) • pauliX, √Jy • pauliIY, √(-Jz) • pauliZ]
  o := -h • pauliZ
  C_symm α := by
    fin_cases α
    · exact transpose_smul_eq_or _ (.inl pauliX_transpose)
    · exact transpose_smul_eq_or _ (.inr pauliIY_transpose)
    · exact transpose_smul_eq_or _ (.inl pauliZ_transpose)
  o_symm := by
    rw [transpose_smul, pauliZ_transpose]

/-- The real antisymmetric `iY` satisfies `(iY) ⊗ (iY) = -(Y ⊗ Y)` over `ℂ`. -/
theorem pauliIY_kronecker_self :
    pauliIY.map (↑) ⊗ₖ pauliIY.map (↑) = -(pauliYc ⊗ₖ pauliYc) := by
  ext ⟨i₁, i₂⟩ ⟨j₁, j₂⟩
  fin_cases i₁ <;> fin_cases i₂ <;> fin_cases j₁ <;> fin_cases j₂ <;>
    simp [pauliIY, pauliYc, kroneckerMap_apply]

/-- The bond matrix of `model Jx Jy Jz h` equals `Jx (X⊗X) + Jy (Y⊗Y) + Jz (Z⊗Z)` for
`Jx ≤ 0`, `0 ≤ Jy`, `Jz ≤ 0`. -/
theorem bondMatrix_eq {Jx Jy Jz h : ℝ} (hJx : Jx ≤ 0) (hJy : 0 ≤ Jy) (hJz : Jz ≤ 0) :
    (model Jx Jy Jz h).bondMatrix =
      (Jx : ℂ) • (pauliXc ⊗ₖ pauliXc) + (Jy : ℂ) • (pauliYc ⊗ₖ pauliYc) +
        (Jz : ℂ) • (pauliZc ⊗ₖ pauliZc) := by
  have hDc : ∀ α, (model Jx Jy Jz h).Dc α = (model Jx Jy Jz h).Cc α :=
    (model Jx Jy Jz h).Dc_eq_of_refl rfl
  have h0 : (model Jx Jy Jz h).Cc 0 = (√(-Jx) : ℂ) • pauliXc := by
    ext i j; simp [RPRing.Cc, model, pauliXc]
  have h1 : (model Jx Jy Jz h).Cc 1 = (√Jy : ℂ) • pauliIY.map (↑) := by
    ext i j; simp [RPRing.Cc, model]
  have h2 : (model Jx Jy Jz h).Cc 2 = (√(-Jz) : ℂ) • pauliZc := by
    ext i j; simp [RPRing.Cc, model, pauliZc]
  have hsq : ∀ (x : ℝ), 0 ≤ x → ((√x : ℂ) * (√x : ℂ)) = (x : ℂ) := fun x hx ↦ by
    exact_mod_cast Real.mul_self_sqrt hx
  rw [RPRing.bondMatrix]
  simp_rw [hDc]
  rw [Fin.sum_univ_three, h0, h1, h2]
  simp only [Matrix.smul_kronecker, Matrix.kronecker_smul, smul_smul,
    hsq (-Jx) (neg_nonneg.mpr hJx), hsq Jy hJy, hsq (-Jz) (neg_nonneg.mpr hJz),
    pauliIY_kronecker_self, Complex.ofReal_neg, smul_neg, neg_smul, neg_add, neg_neg]

/-- The on-site term of `model Jx Jy Jz h` equals `-h Z`. -/
theorem oc_eq (Jx Jy Jz h : ℝ) : (model Jx Jy Jz h).oc = -(h : ℂ) • pauliZc := by
  ext i j
  simp [RPRing.oc, model, pauliZc]

end Leaderboard.Models.XYZField
