/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap

/-!
# The 5-state quantum Potts chain

The periodic 5-state quantum Potts chain on `L` sites (`Fin 5`) at transverse field `g`:

`H_L = -∑ⱼ (5 ∑_{a : Fin 5} P_{a,j} P_{a,j+1} - 1) - g ∑ⱼ (J₅ - 1)_j`,

where `P a = |a⟩⟨a|` and `J₅` is the all-ones `5 × 5` matrix. Setting the traceless diagonal
projectors `Q a = P a - (1/5) • 1` (which satisfy `∑ a, Q a = 0`), the bond interaction satisfies
the exact identity

`-h = 5 ∑ a, Q a ⊗ Q a = 5 ∑ a, P a ⊗ P a - 1`

directly in the physical computational basis with trivial internal reflection `refl = 1` and real
symmetric on-site term `o = -g (J₅ - 1)`. No frame change is needed: `(model g).spectrum` is
directly the physical 5-state quantum Potts spectrum.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.Potts5

open CertifiedGaps

/-- Diagonal basis projector `|a⟩⟨a|` on `Fin 5` over `ℝ`. -/
def P (a : Fin 5) : Matrix (Fin 5) (Fin 5) ℝ :=
  Matrix.of fun i j ↦ if i = a ∧ j = a then 1 else 0

/-- Diagonal basis projector `|a⟩⟨a|` on `Fin 5` over `ℂ`. -/
def Pc (a : Fin 5) : Matrix (Fin 5) (Fin 5) ℂ :=
  Matrix.of fun i j ↦ if i = a ∧ j = a then 1 else 0

/-- The all-ones `5 × 5` matrix over `ℝ`. -/
def J5 : Matrix (Fin 5) (Fin 5) ℝ := Matrix.of fun _ _ ↦ 1

/-- The all-ones `5 × 5` matrix over `ℂ`. -/
def J5c : Matrix (Fin 5) (Fin 5) ℂ := Matrix.of fun _ _ ↦ 1

/-- Traceless diagonal Potts projector `Q a = P a - (1/5) • 1` over `ℝ`. -/
noncomputable def Q (a : Fin 5) : Matrix (Fin 5) (Fin 5) ℝ :=
  P a - (1 / 5 : ℝ) • 1

/-- Traceless diagonal Potts projector `Qc a = Pc a - (1/5) • 1` over `ℂ`. -/
noncomputable def Qc (a : Fin 5) : Matrix (Fin 5) (Fin 5) ℂ :=
  Pc a - ((1 / 5 : ℝ) : ℂ) • 1

theorem P_transpose (a : Fin 5) : (P a)ᵀ = P a := by
  ext i j; simp [P, and_comm]

theorem Q_transpose (a : Fin 5) : (Q a)ᵀ = Q a := by
  rw [Q, transpose_sub, transpose_smul, P_transpose, transpose_one]

theorem J5_transpose : J5ᵀ = J5 := by
  ext i j; simp [J5]

/-- The 5-state quantum Potts chain at transverse field `g` as a reflection-positive ring in the
physical computational basis (`refl = 1`). -/
noncomputable def model (g : ℝ) : RPRing (Fin 5) (Fin 5) where
  C a := Real.sqrt 5 • Q a
  o := (-g) • (J5 - 1)
  C_symm a := .inl (by rw [transpose_smul, Q_transpose])
  o_symm := by rw [transpose_smul, transpose_sub, J5_transpose, transpose_one]

/-- The on-site term of `model g` is the physical transverse field `-g (J₅ - 1)`. -/
theorem oc_eq (g : ℝ) : (model g).oc = ((-g : ℝ) : ℂ) • (J5c - 1) := by
  ext i j
  by_cases h : i = j <;> simp [RPRing.oc, model, J5, J5c, Matrix.one_apply, h]

private theorem Cc_eq (g : ℝ) (a : Fin 5) :
    (model g).Cc a = ((Real.sqrt 5 : ℝ) : ℂ) • Qc a := by
  ext i j
  simp only [RPRing.Cc, model, Matrix.map_apply, Matrix.smul_apply, smul_eq_mul, Q, Qc, P, Pc,
    Matrix.sub_apply, Matrix.of_apply, Matrix.one_apply]
  split_ifs <;> push_cast <;> ring

/-- The bond matrix of `model g` is the physical 5-state Potts interaction
`1 - 5 ∑ a, P_a ⊗ P_a`. -/
theorem bondMatrix_eq (g : ℝ) :
    (model g).bondMatrix = 1 - (5 : ℂ) • ∑ a : Fin 5, Pc a ⊗ₖ Pc a := by
  have hDc (a : Fin 5) : (model g).Dc a = (model g).Cc a := by
    simp [RPRing.Dc, RPRing.Rc, model]
  have hsq : ((Real.sqrt 5 : ℝ) : ℂ) * ((Real.sqrt 5 : ℝ) : ℂ) = (5 : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num)]; norm_num
  have hterm (a : Fin 5) :
      (model g).Cc a ⊗ₖ (model g).Dc a = (5 : ℂ) • (Qc a ⊗ₖ Qc a) := by
    rw [hDc, Cc_eq, smul_kronecker, kronecker_smul, smul_smul, hsq]
  have hPc_off (a i k : Fin 5) (hik : i ≠ k) : Pc a i k = 0 := by
    have : ¬(i = a ∧ k = a) := fun ⟨h1, h2⟩ ↦ hik (h1.trans h2.symm)
    simp [Pc, this]
  have hQc_off (a i k : Fin 5) (hik : i ≠ k) : Qc a i k = 0 := by
    simp [Qc, hPc_off a i k hik, Matrix.one_apply, hik]
  have hsum_Qc : ∑ a : Fin 5, Qc a ⊗ₖ Qc a =
      (∑ a : Fin 5, Pc a ⊗ₖ Pc a) - ((1 / 5 : ℝ) : ℂ) • (1 : Matrix (Fin 5 × Fin 5) _ ℂ) := by
    ext ⟨i, j⟩ ⟨k, l⟩
    simp only [Matrix.sum_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul,
      kroneckerMap_apply, Matrix.one_apply]
    by_cases hik : i = k
    · subst hik
      by_cases hjl : j = l
      · subst hjl
        simp only [Qc, Pc, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply,
          ↓reduceIte, mul_one]
        fin_cases i <;> fin_cases j <;> simp only [Fin.sum_univ_five] <;> norm_num
      · simp [hQc_off _ j l hjl, hPc_off _ j l hjl, hjl]
    · simp [hQc_off _ i k hik, hPc_off _ i k hik, hik]
  rw [RPRing.bondMatrix]
  simp_rw [hterm]
  rw [← Finset.smul_sum, hsum_Qc, smul_sub, smul_smul, neg_sub]
  norm_num

end Leaderboard.Models.Potts5
