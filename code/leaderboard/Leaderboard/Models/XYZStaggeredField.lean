/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Ring.Conjugation
public import CertifiedGaps.Local.SpinHalfRotation

/-!
# The spin-one-half XYZ chain in a staggered field

The periodic antiferromagnetic spin-one-half XYZ chain in a staggered longitudinal field `h` with
nonnegative exchange couplings `Jx, Jy, Jz ≥ 0` on `L` sites (`Fin 2`, basis `(↑, ↓)`):

`physicalHamiltonian Jx Jy Jz h L =`
`∑ⱼ (Jx Sˣⱼ Sˣⱼ₊₁ + Jy Sʸⱼ Sʸⱼ₊₁ + Jz Sᶻⱼ Sᶻⱼ₊₁) - h ∑ⱼ (-1)ʲ Sᶻⱼ`.

Conjugating every odd site of an even ring by the exact orthogonal π-rotation `rot = e^{iπSʸ}`
maps `physicalHamiltonian Jx Jy Jz h L` unitarily to the translation-invariant 1-site
reflection-positive ring `model Jx Jy Jz h` (`physicalHamiltonian_eq`), whose bond factors are
`√Jx Sˣ, √Jy iSʸ, √Jz Sᶻ` (`refl = 1`, zero shift) and whose on-site term is `-h Sᶻ`. Thus
`physicalSpectrum Jx Jy Jz h L = (model Jx Jy Jz h).spectrum L` on every even ring
(`physicalSpectrum_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.XYZStaggeredField

open CertifiedGaps CertifiedGaps.SpinHalf

/-- Real coupling weights `(Jx, Jy, Jz)`. -/
def xyzWeight (Jx Jy Jz : ℝ) : Fin 3 → ℝ := ![Jx, Jy, Jz]

/-- The rotated 1-site spin-½ XYZ staggered-field chain `(Jx, Jy, Jz, h)` as a
reflection-positive ring (`refl = 1`, valid for `0 ≤ Jx`, `0 ≤ Jy`, `0 ≤ Jz`). -/
noncomputable def model (Jx Jy Jz h : ℝ) : RPRing (Fin 2) (Fin 3) where
  C α := Real.sqrt (xyzWeight Jx Jy Jz α) • P α
  o := -h • P 2
  C_symm α := by
    rcases P_symm α with hP | hP
    · left; rw [transpose_smul, hP]
    · right; rw [transpose_smul, hP, smul_neg]
  o_symm := by
    rw [transpose_smul]
    congr 1
    ext i j; fin_cases i <;> fin_cases j <;> norm_num [P]

/-- The physical chain `∑ⱼ (Jx Sˣⱼ Sˣⱼ₊₁ + Jy Sʸⱼ Sʸⱼ₊₁ + Jz Sᶻⱼ Sᶻⱼ₊₁) - h ∑ⱼ (-1)ʲ Sᶻⱼ`. -/
noncomputable def physicalHamiltonian (Jx Jy Jz h : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2) (Fin L → Fin 2) ℂ :=
  ∑ j : Fin L, ∑ α : Fin 3,
      bondOp j (finRotate L j) (((xyzWeight Jx Jy Jz α : ℝ) : ℂ) • (spinHalf α ⊗ₖ spinHalf α)) +
    ∑ j : Fin L, siteOp j (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ) • spinHalf 2)

/-- The physical chain is Hermitian. -/
theorem physicalHamiltonian_isHermitian (Jx Jy Jz h : ℝ) (L : ℕ) :
    (physicalHamiltonian Jx Jy Jz h L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (((xyzWeight Jx Jy Jz α : ℝ) : ℂ) • (spinHalf α ⊗ₖ spinHalf α))ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, (spinHalf_isHermitian α).eq,
      Complex.star_def, Complex.conj_ofReal]
  · change (_ • spinHalf 2)ᴴ = _
    rw [conjTranspose_smul, (spinHalf_isHermitian 2).eq, Complex.star_def, Complex.conj_ofReal]

/-- The spectrum of the physical chain with multiplicity. -/
noncomputable def physicalSpectrum (Jx Jy Jz h : ℝ) (L : ℕ) : (Fin L → Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian Jx Jy Jz h L).eigenvalues

/-- `e^{iπSʸ}` on the odd sites. -/
noncomputable def rotation (L : ℕ) (i : Fin L) : Matrix (Fin 2) (Fin 2) ℂ :=
  if Odd (i : ℕ) then rot else 1

/-- The rotation is unitary. -/
theorem rotation_mul_conjTranspose (L : ℕ) (i : Fin L) : rotation L i * (rotation L i)ᴴ = 1 := by
  unfold rotation; split_ifs
  · exact rot_mul_conjTranspose
  · simp

/-- Each complex rotated bond factor is `√(w_α) • Pc α`. -/
private theorem Cc_eq (Jx Jy Jz h : ℝ) (α : Fin 3) :
    (model Jx Jy Jz h).Cc α = ((Real.sqrt (xyzWeight Jx Jy Jz α) : ℝ) : ℂ) • Pc α := by
  ext a b
  simp [RPRing.Cc, model, Pc]

/-- The rotated bond in either orientation is `w_α (S_α ⊗ S_α)` when `0 ≤ Jx, Jy, Jz`. -/
theorem rotated_bond {Jx Jy Jz : ℝ} (hJx : 0 ≤ Jx) (hJy : 0 ≤ Jy) (hJz : 0 ≤ Jz) (h : ℝ)
    (α : Fin 3) {x y : Matrix (Fin 2) (Fin 2) ℂ}
    (hxy : (x = 1 ∧ y = rot) ∨ (x = rot ∧ y = 1)) :
    -((x * (model Jx Jy Jz h).Cc α * xᴴ) ⊗ₖ (y * (model Jx Jy Jz h).Cc α * yᴴ)) =
      ((xyzWeight Jx Jy Jz α : ℝ) : ℂ) • (spinHalf α ⊗ₖ spinHalf α) := by
  have hw : 0 ≤ xyzWeight Jx Jy Jz α := by
    fin_cases α <;> simpa [xyzWeight]
  have hsq : ((Real.sqrt (xyzWeight Jx Jy Jz α) : ℝ) : ℂ) *
      ((Real.sqrt (xyzWeight Jx Jy Jz α) : ℝ) : ℂ) = ((xyzWeight Jx Jy Jz α : ℝ) : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt hw
  rw [Cc_eq]
  rcases hxy with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;>
  · simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul, Matrix.smul_mul,
      rot_conj_Pc]
    simp only [Pc_eq, smul_smul, kronecker_smul, smul_kronecker, ← neg_smul]
    congr 1
    have hc := neg_s_mul_c_sq α
    linear_combination (((xyzWeight Jx Jy Jz α : ℝ) : ℂ)) * hc - s α * c α ^ 2 * hsq

/-- The rotated on-site term at a site of parity `j` is `-h (-1)ʲ Sᶻ`. -/
theorem rotated_site (Jx Jy Jz h : ℝ) (L : ℕ) (j : Fin L) :
    rotation L j * (model Jx Jy Jz h).oc * (rotation L j)ᴴ =
      (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ)) • spinHalf 2 := by
  unfold rotation
  split_ifs with hj
  · rw [hj.neg_one_pow, rot_conj]
    ext a b; fin_cases a <;> fin_cases b <;>
      simp [RPRing.oc, model, P, spinHalf] <;> norm_num
  · rw [(Nat.not_odd_iff_even.1 hj).neg_one_pow]
    ext a b; fin_cases a <;> fin_cases b <;>
      simp [RPRing.oc, model, P, spinHalf]

/-- **The rotation.** On an even ring the physical XYZ staggered-field chain is the rotated chain
conjugated by `e^{iπSʸ}` on the odd sites. -/
theorem physicalHamiltonian_eq {Jx Jy Jz : ℝ} (hJx : 0 ≤ Jx) (hJy : 0 ≤ Jy) (hJz : 0 ≤ Jz)
    (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian Jx Jy Jz h L =
      piTensor (rotation L) * (model Jx Jy Jz h).hamiltonian L *
        piTensor (fun i ↦ (rotation L i)ᴴ) := by
  rw [(model Jx Jy Jz h).conj_hamiltonian _ (rotation_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    rw [(model Jx Jy Jz h).Dc_eq_of_refl rfl, rotated_bond hJx hJy hJz]
    unfold rotation
    have := odd_finRotate_iff hL j
    by_cases hj : Odd (j : ℕ)
    · right; exact ⟨ite_eq_left hj, ite_eq_right (by rw [this]; exact not_not.mpr hj)⟩
    · left; exact ⟨ite_eq_right hj, ite_eq_left (this.mpr hj)⟩
  · exact Finset.sum_congr rfl fun j _ ↦ by rw [rotated_site]

/-- On an even ring the physical and rotated XYZ staggered-field chains have the same spectrum. -/
theorem physicalSpectrum_eq {Jx Jy Jz : ℝ} (hJx : 0 ≤ Jx) (hJy : 0 ≤ Jy) (hJz : 0 ≤ Jz)
    (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum Jx Jy Jz h L = (model Jx Jy Jz h).spectrum L :=
  (model Jx Jy Jz h).eigenvalues_eq_spectrum _ (rotation_mul_conjTranspose L) _
    (physicalHamiltonian_eq hJx hJy hJz h hL)

end Leaderboard.Models.XYZStaggeredField
