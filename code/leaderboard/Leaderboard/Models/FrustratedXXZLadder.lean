/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.SpinHalf

/-!
# The frustrated two-leg spin-1/2 XXZ ladder

The periodic two-leg spin-1/2 XXZ ladder with cross-plaquette diagonal exchange `Jx ∈ [-1, 1]`,
anisotropy `Δ ≥ 0`, and rung coupling `J⊥` on `L` two-spin rungs (`Fin 2 × Fin 2`):

`H_L = ∑ⱼ [ h_XXZ((1,j),(1,j+1); Δ) + h_XXZ((2,j),(2,j+1); Δ)`
`           + Jx (h_XXZ((1,j),(2,j+1); Δ) + h_XXZ((2,j),(1,j+1); Δ))`
`           + J⊥ h_XXZ((1,j),(2,j); Δ) ]`,

where `h_XXZ(a,b; Δ) = S_a^x S_b^x + S_a^y S_b^y + Δ S_a^z S_b^z`
`= S_a^x S_b^x - (i S_a^y)(i S_b^y) + Δ S_a^z S_b^z`.

In the unrotated physical `S^z` basis (zero frame change, zero constant shift), the real symmetric
involution `refl = (2i S^y) ⊗ (2i S^y)` satisfies `refl * o * refl = o` and turns
`-∑ α, Cc α ⊗ Dc α` directly into the exact frustrated two-leg XXZ bond for every `-1 ≤ Jx ≤ 1`
and `0 ≤ Δ` (`bondMatrix_eq`), with on-site rung term `o = J⊥ h_XXZ(1, 2; Δ)` (`oc_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.FrustratedXXZLadder

open CertifiedGaps SpinHalf

/-- The single-spin π-rotation `2i S^y = !![0, 1; -1, 0]` (`rotYᵀ = -rotY`, `rotY² = -1`). -/
def rotY : Matrix (Fin 2) (Fin 2) ℝ := !![0, 1; -1, 0]

private theorem rotY_transpose : rotYᵀ = -rotY := by
  ext i j; fin_cases i <;> fin_cases j <;> norm_num [rotY]

private theorem rotY_mul_self : rotY * rotY = -1 := by
  ext i j; fin_cases i <;> fin_cases j <;> norm_num [rotY, Matrix.mul_apply]

private theorem rotY_P_rotY (k : Fin 3) :
    rotY * P k * rotY = if k = 1 then -P k else P k := by
  fin_cases k <;>
    (ext i j; fin_cases i <;> fin_cases j <;> norm_num [rotY, P, Matrix.mul_apply])

/-- Nonnegative real weight of bond factor `α = (sign, axis) ∈ Fin 2 × Fin 3`. -/
noncomputable def wt (Jx Δ : ℝ) (α : Fin 2 × Fin 3) : ℝ :=
  (if α.1 = 0 then (1 + Jx) / 2 else (1 - Jx) / 2) * (if α.2 = 2 then Δ else 1)

/-- The real symmetric/antisymmetric rung operator `S₁^α ± S₂^α` (with `i S^y` for `α = 1`). -/
noncomputable def rungOp (α : Fin 2 × Fin 3) :
    Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ :=
  if α.1 = 0 then P α.2 ⊗ₖ 1 + 1 ⊗ₖ P α.2 else P α.2 ⊗ₖ 1 - 1 ⊗ₖ P α.2

private theorem rungOp_symm (α : Fin 2 × Fin 3) :
    (rungOp α)ᵀ = rungOp α ∨ (rungOp α)ᵀ = -rungOp α := by
  rcases α with ⟨s, k⟩
  rcases P_symm k with hk | hk
  · left
    by_cases hs : s = 0 <;>
      simp [rungOp, hs, transpose_add, transpose_sub, ← kroneckerMap_transpose, hk]
  · right
    by_cases hs : s = 0 <;>
      (simp only [rungOp, hs, ite_true, ite_false, transpose_add, transpose_sub,
        ← kroneckerMap_transpose, transpose_one, hk];
       ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply]; ring)

/-- The real symmetric rung XXZ exchange `S₁^x S₂^x - (i S₁^y)(i S₂^y) + Δ S₁^z S₂^z`. -/
noncomputable def rungXXZ (Δ : ℝ) : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ :=
  P 0 ⊗ₖ P 0 - P 1 ⊗ₖ P 1 + Δ • (P 2 ⊗ₖ P 2)

/-- The frustrated two-leg spin-1/2 XXZ ladder `(Jx, Δ, J⊥)` as a reflection-positive ring of
rungs in the unrotated physical `S^z` basis (`refl = (2i S^y) ⊗ (2i S^y)`). -/
noncomputable def model (Jx Δ Jperp : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2 × Fin 3) where
  C α := Real.sqrt (wt Jx Δ α) • rungOp α
  o := Jperp • rungXXZ Δ
  C_symm α := by
    rcases rungOp_symm α with h | h
    · left; simp [transpose_smul, h]
    · right; simp [transpose_smul, h]
  o_symm := by
    have h0 : (P 0)ᵀ = P 0 := by ext i j; fin_cases i <;> fin_cases j <;> norm_num [P]
    have h1 : (P 1)ᵀ = -P 1 := by ext i j; fin_cases i <;> fin_cases j <;> norm_num [P]
    have h2 : (P 2)ᵀ = P 2 := by ext i j; fin_cases i <;> fin_cases j <;> norm_num [P]
    simp only [rungXXZ, transpose_smul, transpose_add, transpose_sub, ← kroneckerMap_transpose,
      h0, h1, h2]
    ext ⟨a, b⟩ ⟨c, e⟩
    simp [kroneckerMap_apply]
  refl := rotY ⊗ₖ rotY
  refl_symm := by
    rw [← kroneckerMap_transpose, rotY_transpose]
    ext ⟨a, b⟩ ⟨c, e⟩
    simp [kroneckerMap_apply]
  refl_sq := by
    rw [← mul_kronecker_mul, rotY_mul_self]
    ext ⟨a, b⟩ ⟨c, e⟩
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;> simp [kroneckerMap_apply]
  refl_o := by
    have hpair (k : Fin 3) :
        (rotY ⊗ₖ rotY) * (P k ⊗ₖ P k) * (rotY ⊗ₖ rotY) = P k ⊗ₖ P k := by
      rw [← mul_kronecker_mul, ← mul_kronecker_mul, rotY_P_rotY]
      split_ifs <;> (ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply])
    simp only [rungXXZ, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.add_mul,
      Matrix.mul_sub, Matrix.sub_mul, hpair]

noncomputable def Pc (k : Fin 3) : Matrix (Fin 2) (Fin 2) ℂ := (P k).map Complex.ofReal

/-- The on-site rung term of `model Jx Δ Jperp` is
`J⊥ (S₁^x S₂^x - (i S₁^y)(i S₂^y) + Δ S₁^z S₂^z)`. -/
theorem oc_eq (Jx Δ Jperp : ℝ) :
    (model Jx Δ Jperp).oc =
      (Jperp : ℂ) • (Pc 0 ⊗ₖ Pc 0 - Pc 1 ⊗ₖ Pc 1 + (Δ : ℂ) • (Pc 2 ⊗ₖ Pc 2)) := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.oc, model, rungXXZ, Pc, P, kroneckerMap_apply]

private theorem refl_rungOp_refl (α : Fin 2 × Fin 3) :
    (rotY ⊗ₖ rotY) * rungOp α * (rotY ⊗ₖ rotY) =
      if α.2 = 1 then rungOp α else -rungOp α := by
  have h1 (k : Fin 3) :
      (rotY ⊗ₖ rotY) * (P k ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℝ)) * (rotY ⊗ₖ rotY) =
        if k = 1 then P k ⊗ₖ 1 else -(P k ⊗ₖ 1) := by
    rw [← mul_kronecker_mul, ← mul_kronecker_mul, mul_one, rotY_P_rotY, rotY_mul_self]
    split_ifs <;> (ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply])
  have h2 (k : Fin 3) :
      (rotY ⊗ₖ rotY) * ((1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ P k) * (rotY ⊗ₖ rotY) =
        if k = 1 then 1 ⊗ₖ P k else -(1 ⊗ₖ P k) := by
    rw [← mul_kronecker_mul, ← mul_kronecker_mul, mul_one, rotY_P_rotY, rotY_mul_self]
    split_ifs <;> (ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply])
  rcases α with ⟨s, k⟩
  by_cases hs : s = 0
  · simp only [rungOp, hs, ite_true, Matrix.mul_add, Matrix.add_mul, h1, h2]
    split_ifs <;> abel
  · simp only [rungOp, hs, ite_false, Matrix.mul_sub, Matrix.sub_mul, h1, h2]
    split_ifs <;> abel

/-- For every `-1 ≤ Jx ≤ 1` and `0 ≤ Δ`, the bond matrix of `model Jx Δ Jperp` is the exact
frustrated two-leg XXZ inter-rung interaction `h_11 + h_22 + Jx (h_12 + h_21)`. -/
theorem bondMatrix_eq {Jx Δ : ℝ} (hlo : -1 ≤ Jx) (hhi : Jx ≤ 1) (hΔ : 0 ≤ Δ) (Jperp : ℝ) :
    (model Jx Δ Jperp).bondMatrix =
      ((Pc 0 ⊗ₖ 1) ⊗ₖ (Pc 0 ⊗ₖ 1) + (1 ⊗ₖ Pc 0) ⊗ₖ (1 ⊗ₖ Pc 0)
        + (Jx : ℂ) • ((Pc 0 ⊗ₖ 1) ⊗ₖ (1 ⊗ₖ Pc 0) + (1 ⊗ₖ Pc 0) ⊗ₖ (Pc 0 ⊗ₖ 1)))
      - ((Pc 1 ⊗ₖ 1) ⊗ₖ (Pc 1 ⊗ₖ 1) + (1 ⊗ₖ Pc 1) ⊗ₖ (1 ⊗ₖ Pc 1)
        + (Jx : ℂ) • ((Pc 1 ⊗ₖ 1) ⊗ₖ (1 ⊗ₖ Pc 1) + (1 ⊗ₖ Pc 1) ⊗ₖ (Pc 1 ⊗ₖ 1)))
      + (Δ : ℂ) • ((Pc 2 ⊗ₖ 1) ⊗ₖ (Pc 2 ⊗ₖ 1) + (1 ⊗ₖ Pc 2) ⊗ₖ (1 ⊗ₖ Pc 2)
        + (Jx : ℂ) • ((Pc 2 ⊗ₖ 1) ⊗ₖ (1 ⊗ₖ Pc 2) + (1 ⊗ₖ Pc 2) ⊗ₖ (Pc 2 ⊗ₖ 1))) := by
  have hwt_nonneg (α : Fin 2 × Fin 3) : 0 ≤ wt Jx Δ α := by
    simp only [wt]
    apply mul_nonneg <;> split_ifs <;> linarith
  have hDc (α : Fin 2 × Fin 3) :
      (model Jx Δ Jperp).Dc α =
        if α.2 = 1 then (model Jx Δ Jperp).Cc α else -(model Jx Δ Jperp).Cc α := by
    have hr : (model Jx Δ Jperp).refl * (model Jx Δ Jperp).C α * (model Jx Δ Jperp).refl =
        if α.2 = 1 then (model Jx Δ Jperp).C α else -(model Jx Δ Jperp).C α := by
      simp only [model, Matrix.mul_smul, Matrix.smul_mul, refl_rungOp_refl]
      split_ifs <;> simp
    have hmap : ((model Jx Δ Jperp).refl * (model Jx Δ Jperp).C α *
        (model Jx Δ Jperp).refl).map Complex.ofReal = (model Jx Δ Jperp).Dc α := by
      ext i j
      simp [RPRing.Dc, RPRing.Cc, RPRing.Rc, Matrix.mul_apply]
    rw [← hmap, hr]
    split_ifs
    · rfl
    · ext i j; simp [RPRing.Cc]
  have hterm (α : Fin 2 × Fin 3) :
      (model Jx Δ Jperp).Cc α ⊗ₖ (model Jx Δ Jperp).Dc α =
        (if α.2 = 1 then (wt Jx Δ α : ℂ) else -(wt Jx Δ α : ℂ)) •
          ((rungOp α).map Complex.ofReal ⊗ₖ (rungOp α).map Complex.ofReal) := by
    rw [hDc]
    have hCc : (model Jx Δ Jperp).Cc α =
        ((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) • (rungOp α).map Complex.ofReal := by
      ext i j; simp [RPRing.Cc, model]
    have hsq : ((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) * ((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) =
        (wt Jx Δ α : ℂ) := by
      rw [← Complex.ofReal_mul, Real.mul_self_sqrt (hwt_nonneg α)]
    rw [hCc]
    split_ifs
    · rw [smul_kronecker, kronecker_smul, smul_smul, hsq]
    · ext ⟨p1, p2⟩ ⟨q1, q2⟩
      simp only [kroneckerMap_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
      calc
        ((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) * (rungOp α).map Complex.ofReal p1 q1 *
            -(((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) * (rungOp α).map Complex.ofReal p2 q2)
          = -(((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ) * ((Real.sqrt (wt Jx Δ α) : ℝ) : ℂ)) *
              ((rungOp α).map Complex.ofReal p1 q1 * (rungOp α).map Complex.ofReal p2 q2) := by
            ring
        _ = -(wt Jx Δ α : ℂ) *
              ((rungOp α).map Complex.ofReal p1 q1 * (rungOp α).map Complex.ofReal p2 q2) := by
            rw [hsq]
  have hrung (s : Fin 2) (k : Fin 3) :
      (rungOp (s, k)).map Complex.ofReal =
        if s = 0 then Pc k ⊗ₖ 1 + 1 ⊗ₖ Pc k else Pc k ⊗ₖ 1 - 1 ⊗ₖ Pc k := by
    ext ⟨a, b⟩ ⟨c, e⟩
    fin_cases s <;> fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
      simp [rungOp, Pc, kroneckerMap_apply]
  rw [RPRing.bondMatrix]
  simp_rw [hterm]
  rw [Fintype.sum_prod_type_right, Fin.sum_univ_three]
  simp_rw [Fin.sum_univ_two, hrung]
  ext ⟨p1, p2⟩ ⟨q1, q2⟩
  simp only [wt, Matrix.neg_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply,
    smul_eq_mul, kroneckerMap_apply, ite_true, ite_false, Fin.isValue, Fin.reduceEq]
  push_cast
  ring

end Leaderboard.Models.FrustratedXXZLadder
