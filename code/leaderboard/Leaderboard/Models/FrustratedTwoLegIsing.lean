/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.Pauli

/-!
# The frustrated two-leg transverse-field Ising ladder

The periodic two-leg transverse-field Ising ladder with diagonal (cross-plaquette) coupling
`Jx ∈ [-1, 1]` on `L` two-spin rungs (`Fin 2 × Fin 2`):

`H_L = -∑ⱼ [ Z₁ⱼ Z₁,ⱼ₊₁ + Z₂ⱼ Z₂,ⱼ₊₁ + Jx (Z₁ⱼ Z₂,ⱼ₊₁ + Z₂ⱼ Z₁,ⱼ₊₁) + Z₁ⱼ Z₂ⱼ ]`
`      - g ∑ⱼ (X₁ⱼ + X₂ⱼ)`.

In the unrotated physical `Z`-basis (`refl = 1`, zero constant shift), the exact rank-2 identity

`-h = ((1 + Jx)/2) (Z₁ + Z₂) ⊗ (Z₁ + Z₂) + ((1 - Jx)/2) (Z₁ - Z₂) ⊗ (Z₁ - Z₂)`

defines the reflection-positive ring `model Jx g` for all `-1 ≤ Jx ≤ 1` (`bondMatrix_eq`), with
on-site term `o = -Z₁ Z₂ - g (X₁ + X₂)` (`oc_eq`). No frame change is needed:
`(model Jx g).spectrum` is directly the physical spectrum.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.FrustratedTwoLegIsing

open CertifiedGaps

/-- The frustrated two-leg TFIM ladder `(Jx, g)` as a reflection-positive ring of rungs in the
unrotated physical `Z`-basis (`refl = 1`, valid for `-1 ≤ Jx ≤ 1`). -/
noncomputable def model (Jx g : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2) where
  C := ![Real.sqrt ((1 + Jx) / 2) • (pauliZ ⊗ₖ 1 + 1 ⊗ₖ pauliZ),
         Real.sqrt ((1 - Jx) / 2) • (pauliZ ⊗ₖ 1 - 1 ⊗ₖ pauliZ)]
  o := -(pauliZ ⊗ₖ pauliZ) - g • (pauliX ⊗ₖ 1 + 1 ⊗ₖ pauliX)
  C_symm α := by
    left
    fin_cases α <;> simp [transpose_smul, transpose_add, transpose_sub,
      ← kroneckerMap_transpose, pauliZ_transpose]
  o_symm := by
    simp [transpose_sub, transpose_add, transpose_smul, ← kroneckerMap_transpose,
      pauliZ_transpose, pauliX_transpose]

def pauliZc : Matrix (Fin 2) (Fin 2) ℂ := pauliZ.map Complex.ofReal
def pauliXc : Matrix (Fin 2) (Fin 2) ℂ := pauliX.map Complex.ofReal

/-- The on-site term of `model Jx g` is `-Z₁ Z₂ - g (X₁ + X₂)`. -/
theorem oc_eq (Jx g : ℝ) :
    (model Jx g).oc = -(pauliZc ⊗ₖ pauliZc) - (g : ℂ) • (pauliXc ⊗ₖ 1 + 1 ⊗ₖ pauliXc) := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.oc, model, pauliZc, pauliXc, pauliZ, pauliX, kroneckerMap_apply]

/-- For every `-1 ≤ Jx ≤ 1`, the bond matrix of `model Jx g` is the exact frustrated two-leg
Ising bond `-(Z₁⊗Z₁ + Z₂⊗Z₂ + Jx (Z₁⊗Z₂ + Z₂⊗Z₁))`. -/
theorem bondMatrix_eq {Jx : ℝ} (hlo : -1 ≤ Jx) (hhi : Jx ≤ 1) (g : ℝ) :
    (model Jx g).bondMatrix =
      -((pauliZc ⊗ₖ 1) ⊗ₖ (pauliZc ⊗ₖ 1) + (1 ⊗ₖ pauliZc) ⊗ₖ (1 ⊗ₖ pauliZc) +
        (Jx : ℂ) • ((pauliZc ⊗ₖ 1) ⊗ₖ (1 ⊗ₖ pauliZc) + (1 ⊗ₖ pauliZc) ⊗ₖ (pauliZc ⊗ₖ 1))) := by
  have hDc (α : Fin 2) : (model Jx g).Dc α = (model Jx g).Cc α :=
    (model Jx g).Dc_eq_of_refl rfl α
  have hsp : ((Real.sqrt ((1 + Jx) / 2) : ℝ) : ℂ) * ((Real.sqrt ((1 + Jx) / 2) : ℝ) : ℂ) =
      (((1 + Jx) / 2 : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  have hsm : ((Real.sqrt ((1 - Jx) / 2) : ℝ) : ℂ) * ((Real.sqrt ((1 - Jx) / 2) : ℝ) : ℂ) =
      (((1 - Jx) / 2 : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  have hCc0 : (model Jx g).Cc 0 =
      ((Real.sqrt ((1 + Jx) / 2) : ℝ) : ℂ) • (pauliZc ⊗ₖ 1 + 1 ⊗ₖ pauliZc) := by
    ext ⟨a, b⟩ ⟨c, e⟩
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
      simp [RPRing.Cc, model, pauliZc, pauliZ, kroneckerMap_apply] <;> ring
  have hCc1 : (model Jx g).Cc 1 =
      ((Real.sqrt ((1 - Jx) / 2) : ℝ) : ℂ) • (pauliZc ⊗ₖ 1 - 1 ⊗ₖ pauliZc) := by
    ext ⟨a, b⟩ ⟨c, e⟩
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
      simp [RPRing.Cc, model, pauliZc, pauliZ, kroneckerMap_apply]
  rw [RPRing.bondMatrix]
  simp_rw [hDc]
  rw [Fin.sum_univ_two, hCc0, hCc1, smul_kronecker, kronecker_smul, smul_smul, hsp,
    smul_kronecker, kronecker_smul, smul_smul, hsm]
  congr 1
  set Z1 : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := pauliZc ⊗ₖ 1
  set Z2 : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := 1 ⊗ₖ pauliZc
  ext ⟨p1, p2⟩ ⟨q1, q2⟩
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul,
    kroneckerMap_apply]
  push_cast
  ring

end Leaderboard.Models.FrustratedTwoLegIsing
