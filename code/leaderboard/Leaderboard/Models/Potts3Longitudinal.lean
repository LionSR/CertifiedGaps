/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap

/-!
# The 3-state quantum Potts chain in transverse and longitudinal fields

`H_L(g, h) = -∑ⱼ (Zⱼ Zⱼ₊₁† + Zⱼ† Zⱼ₊₁) - g ∑ⱼ (Xⱼ + Xⱼ†) - h ∑ⱼ (Zⱼ + Zⱼ†)` on a periodic ring of
`L` sites (`d = 3`, computational basis `|0⟩, |1⟩, |2⟩`, `g ≥ 0`, `h > 0`).

In the physical computational basis with trivial internal reflection `F = 1`, every term is real
symmetric and reflection positivity holds with no basis change:

* `-h_bond = 3 δ_{a,b} - 1 = 2 C₁ ⊗ C₁ + 6 C₂ ⊗ C₂`, where `C₁ = diag(1, -1/2, -1/2)` and
  `C₂ = diag(0, 1/2, -1/2)`;
* `o = -g (X + X†) - h (Z + Z†)`, where `X + X† = J₃ - I₃` (`shiftSum`) and
  `Z + Z† = diag(2, -1, -1)` (`diagField`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.Potts3Longitudinal

open CertifiedGaps

/-- First diagonal RP factor `C₁ = diag(1, -1/2, -1/2)`. -/
noncomputable def C1 : Matrix (Fin 3) (Fin 3) ℝ := diagonal ![1, -1 / 2, -1 / 2]

/-- Second diagonal RP factor `C₂ = diag(0, 1/2, -1/2)`. -/
noncomputable def C2 : Matrix (Fin 3) (Fin 3) ℝ := diagonal ![0, 1 / 2, -1 / 2]

/-- Transverse Potts flip operator `X + X† = J₃ - I₃`. -/
def shiftSum : Matrix (Fin 3) (Fin 3) ℝ := of fun a b ↦ if a = b then 0 else 1

/-- Longitudinal Potts field operator `Z + Z† = diag(2, -1, -1)`. -/
def diagField : Matrix (Fin 3) (Fin 3) ℝ := diagonal ![2, -1, -1]

/-- Physical two-site Potts bond `-(Z ⊗ Z† + Z† ⊗ Z) = -(3 δ_{a,b} - 1)` in the computational
basis. -/
def physicalBond : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  diagonal fun p ↦ if p.1 = p.2 then (-2 : ℂ) else 1

theorem shiftSum_transpose : shiftSumᵀ = shiftSum := by
  ext a b
  by_cases h : a = b <;> simp [shiftSum, h, eq_comm]

/-- The 3-state quantum Potts chain in transverse field `g` and longitudinal field `h`, directly
in the physical computational basis. -/
noncomputable def model (g h : ℝ) : RPRing (Fin 3) (Fin 2) where
  C α := if α = 0 then Real.sqrt 2 • C1 else Real.sqrt 6 • C2
  o := -g • shiftSum - h • diagField
  C_symm α := by
    split_ifs
    · exact .inl (by rw [transpose_smul, C1, diagonal_transpose])
    · exact .inl (by rw [transpose_smul, C2, diagonal_transpose])
  o_symm := by
    rw [transpose_sub, transpose_smul, transpose_smul, shiftSum_transpose, diagField,
      diagonal_transpose]

/-- The bond term `-∑_α Cc α ⊗ Dc α` equals the physical Potts bond `-(3 δ_{a,b} - 1)`. -/
theorem bond_eq (g h : ℝ) :
    -∑ α : Fin 2, (model g h).Cc α ⊗ₖ (model g h).Dc α = physicalBond := by
  have h2c : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by
    exact_mod_cast Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  have h6c : ((Real.sqrt 6 : ℝ) : ℂ) ^ 2 = 6 := by
    exact_mod_cast Real.sq_sqrt (show (0 : ℝ) ≤ 6 by norm_num)
  have hD : ∀ α : Fin 2, (model g h).Dc α = (model g h).Cc α :=
    fun α ↦ (model g h).Dc_eq_of_refl rfl α
  simp_rw [hD]
  ext ⟨a, b⟩ ⟨a', b'⟩
  simp only [Fin.sum_univ_two, Matrix.neg_apply, Matrix.add_apply, kroneckerMap_apply,
    RPRing.Cc, model, Matrix.map_apply, Matrix.smul_apply, smul_eq_mul, ite_true,
    show (1 : Fin 2) ≠ 0 by decide, ite_false, physicalBond, diagonal_apply, Prod.mk.injEq]
  by_cases ha : a = a'
  · subst ha
    by_cases hb : b = b'
    · subst hb
      fin_cases a <;> fin_cases b <;>
        (simp [C1, C2]; ring_nf; norm_num [h2c, h6c])
    · simp [C1, C2, hb]
  · simp [C1, C2, ha]

/-- The complex on-site term of `model g h` equals `-g (X + X†) - h (Z + Z†)`. -/
theorem oc_eq (g h : ℝ) :
    (model g h).oc =
      ((-g : ℝ) : ℂ) • shiftSum.map Complex.ofReal -
        (h : ℂ) • diagField.map Complex.ofReal := by
  ext a b
  simp [RPRing.oc, model, Matrix.map_apply, Complex.ofReal_sub, Complex.ofReal_mul,
    Complex.ofReal_neg]

end Leaderboard.Models.Potts3Longitudinal
