/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Ring.Conjugation

/-!
# The spin-one XXZ chain in a staggered field

The periodic antiferromagnetic spin-one XXZ chain in a staggered longitudinal field `h` with
anisotropy `Δ ≥ 0` on `L` sites (`Fin 3`, physical `S^z` basis `{|+1⟩, |0⟩, |-1⟩}`):

`physicalHamiltonian Δ h L = ∑ⱼ (Sˣⱼ Sˣⱼ₊₁ + Sʸⱼ Sʸⱼ₊₁ + Δ Sᶻⱼ Sᶻⱼ₊₁) - h ∑ⱼ (-1)ʲ Sᶻⱼ`.

Conjugating every odd site of an even ring by the exact orthogonal π-rotation
`rot1 = e^{iπ S^y} = antidiag(1, -1, 1)` maps `physicalHamiltonian Δ h L` unitarily to the
translation-invariant 1-site reflection-positive ring `model Δ h` (`physicalHamiltonian_eq`),
whose bond factors are `√(1/2) X̃`, `√(1/2) Ã`, and `√Δ Sᶻ` (`refl = 1`, zero shift) and whose
on-site term is `-h Sᶻ`. Thus `physicalSpectrum Δ h L = (model Δ h).spectrum L` on every even ring
(`physicalSpectrum_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneXXZStaggeredField

open CertifiedGaps

/-- Exact integer spin-1 matrices `X̃ = √2 Sˣ`, `Ã = i√2 Sʸ`, and `Sᶻ` in the `Sᶻ` basis. -/
def Xtilde : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; 1, 0, 1; 0, 1, 0]
def Atilde : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; -1, 0, 1; 0, -1, 0]
def SzMat : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, 0, 0; 0, 0, -1]

/-- The rotated 1-site spin-1 XXZ staggered-field chain `(Δ, h)` as a reflection-positive ring
(`refl = 1`, valid for `0 ≤ Δ`). -/
noncomputable def model (Δ h : ℝ) : RPRing (Fin 3) (Fin 3) where
  C := ![Real.sqrt (1 / 2) • Xtilde, Real.sqrt (1 / 2) • Atilde, Real.sqrt Δ • SzMat]
  o := -h • SzMat
  C_symm α := by
    fin_cases α
    · left; ext i j; fin_cases i <;> fin_cases j <;> norm_num [Xtilde]
    · right; ext i j; fin_cases i <;> fin_cases j <;> norm_num [Atilde]
    · left; ext i j; fin_cases i <;> fin_cases j <;> norm_num [SzMat]
  o_symm := by
    ext i j; fin_cases i <;> fin_cases j <;> norm_num [SzMat]

/-- The complex physical `Sᶻ`-basis spin-1 matrices `Sˣ, Sʸ, Sᶻ`. -/
noncomputable def spinOneSz : Fin 3 → Matrix (Fin 3) (Fin 3) ℂ :=
  ![((Real.sqrt (1 / 2) : ℝ) : ℂ) • Xtilde.map Complex.ofReal,
    (-Complex.I * ((Real.sqrt (1 / 2) : ℝ) : ℂ)) • Atilde.map Complex.ofReal,
    SzMat.map Complex.ofReal]

/-- The complex XXZ coupling weights `(1, 1, Δ)`. -/
def xxzWeight (Δ : ℝ) : Fin 3 → ℂ := ![1, 1, (Δ : ℂ)]

/-- Each physical spin-1 matrix `S^α` is Hermitian. -/
theorem spinOneSz_isHermitian (α : Fin 3) : (spinOneSz α).IsHermitian := by
  fin_cases α
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [spinOneSz, Xtilde, Matrix.conjTranspose_apply, Complex.conj_ofReal]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [spinOneSz, Atilde, Matrix.conjTranspose_apply, Complex.conj_ofReal]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [spinOneSz, SzMat, Matrix.conjTranspose_apply]

/-- The physical spin-1 XXZ chain in a staggered field on a ring of `L` sites:
`∑ⱼ (Sˣⱼ Sˣⱼ₊₁ + Sʸⱼ Sʸⱼ₊₁ + Δ Sᶻⱼ Sᶻⱼ₊₁) - h ∑ⱼ (-1)ʲ Sᶻⱼ`. -/
noncomputable def physicalHamiltonian (Δ h : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  ∑ j : Fin L, ∑ α : Fin 3,
      bondOp j (finRotate L j) (xxzWeight Δ α • (spinOneSz α ⊗ₖ spinOneSz α)) +
    ∑ j : Fin L, siteOp j (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ) • spinOneSz 2)

/-- The physical spin-1 XXZ staggered-field Hamiltonian is Hermitian. -/
theorem physicalHamiltonian_isHermitian (Δ h : ℝ) (L : ℕ) :
    (physicalHamiltonian Δ h L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (xxzWeight Δ α • (spinOneSz α ⊗ₖ spinOneSz α))ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, (spinOneSz_isHermitian α).eq]
    fin_cases α <;> simp [xxzWeight, Complex.conj_ofReal]
  · change (_ • spinOneSz 2)ᴴ = _
    rw [conjTranspose_smul, (spinOneSz_isHermitian 2).eq, Complex.star_def, Complex.conj_ofReal]

/-- The physical spectrum of the spin-1 XXZ chain in a staggered field, with multiplicity. -/
noncomputable def physicalSpectrum (Δ h : ℝ) (L : ℕ) : (Fin L → Fin 3) → ℝ :=
  (physicalHamiltonian_isHermitian Δ h L).eigenvalues

/-- The single-site orthogonal π-rotation `R₁ = e^{iπ Sʸ} = antidiag(1, -1, 1)`. -/
def rot1 : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 1; 0, -1, 0; 1, 0, 0]

private theorem rot1_conjTranspose : rot1ᴴ = rot1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [rot1, Matrix.conjTranspose_apply]

private theorem rot1_mul_conjTranspose : rot1 * rot1ᴴ = 1 := by
  rw [rot1_conjTranspose]
  ext i j; fin_cases i <;> fin_cases j <;> simp [rot1, Matrix.mul_apply, Fin.sum_univ_three]

/-- `e^{iπ Sʸ}` on the odd sites. -/
noncomputable def rotation (L : ℕ) (i : Fin L) : Matrix (Fin 3) (Fin 3) ℂ :=
  if Odd (i : ℕ) then rot1 else 1

private theorem rotation_mul_conjTranspose (L : ℕ) (i : Fin L) :
    rotation L i * (rotation L i)ᴴ = 1 := by
  unfold rotation; split_ifs
  · exact rot1_mul_conjTranspose
  · simp

private theorem rot1_conj_Xtilde :
    rot1 * Xtilde.map Complex.ofReal * rot1ᴴ = -Xtilde.map Complex.ofReal := by
  rw [rot1_conjTranspose]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot1, Xtilde, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private theorem rot1_conj_Atilde :
    rot1 * Atilde.map Complex.ofReal * rot1ᴴ = Atilde.map Complex.ofReal := by
  rw [rot1_conjTranspose]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot1, Atilde, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private theorem rot1_conj_SzMat :
    rot1 * SzMat.map Complex.ofReal * rot1ᴴ = -SzMat.map Complex.ofReal := by
  rw [rot1_conjTranspose]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot1, SzMat, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three]

private theorem rotated_bond {Δ : ℝ} (hΔ : 0 ≤ Δ) (h : ℝ) (α : Fin 3)
    {x y : Matrix (Fin 3) (Fin 3) ℂ} (hxy : (x = 1 ∧ y = rot1) ∨ (x = rot1 ∧ y = 1)) :
    -((x * (model Δ h).Cc α * xᴴ) ⊗ₖ (y * (model Δ h).Cc α * yᴴ)) =
      xxzWeight Δ α • (spinOneSz α ⊗ₖ spinOneSz α) := by
  have hCc0 : (model Δ h).Cc 0 = ((Real.sqrt (1 / 2) : ℝ) : ℂ) • Xtilde.map Complex.ofReal := by
    ext i j; simp [RPRing.Cc, model]
  have hCc1 : (model Δ h).Cc 1 = ((Real.sqrt (1 / 2) : ℝ) : ℂ) • Atilde.map Complex.ofReal := by
    ext i j; simp [RPRing.Cc, model]
  have hCc2 : (model Δ h).Cc 2 = ((Real.sqrt Δ : ℝ) : ℂ) • SzMat.map Complex.ofReal := by
    ext i j; simp [RPRing.Cc, model]
  have hsqΔ : ((Real.sqrt Δ : ℝ) : ℂ) * ((Real.sqrt Δ : ℝ) : ℂ) = (Δ : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt hΔ]
  rcases hxy with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · fin_cases α
    · change -((1 * (model Δ h).Cc 0 * 1ᴴ) ⊗ₖ (rot1 * (model Δ h).Cc 0 * rot1ᴴ)) =
        xxzWeight Δ 0 • (spinOneSz 0 ⊗ₖ spinOneSz 0)
      rw [hCc0]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_Xtilde]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp [spinOneSz, xxzWeight, kroneckerMap_apply]
    · change -((1 * (model Δ h).Cc 1 * 1ᴴ) ⊗ₖ (rot1 * (model Δ h).Cc 1 * rot1ᴴ)) =
        xxzWeight Δ 1 • (spinOneSz 1 ⊗ₖ spinOneSz 1)
      rw [hCc1]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_Atilde]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp only [spinOneSz, xxzWeight, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
        kroneckerMap_apply, Matrix.cons_val_one, Matrix.cons_val_zero, one_mul]
      linear_combination
        (((Real.sqrt (1 / 2) : ℝ) : ℂ) * (Atilde.map Complex.ofReal a c) *
          (((Real.sqrt (1 / 2) : ℝ) : ℂ) * (Atilde.map Complex.ofReal b d))) *
          Complex.I_sq.symm
    · change -((1 * (model Δ h).Cc 2 * 1ᴴ) ⊗ₖ (rot1 * (model Δ h).Cc 2 * rot1ᴴ)) =
        xxzWeight Δ 2 • (spinOneSz 2 ⊗ₖ spinOneSz 2)
      rw [hCc2]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_SzMat]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp only [spinOneSz, xxzWeight, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
        kroneckerMap_apply, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
      linear_combination (SzMat.map Complex.ofReal a c * SzMat.map Complex.ofReal b d) * hsqΔ
  · fin_cases α
    · change -((rot1 * (model Δ h).Cc 0 * rot1ᴴ) ⊗ₖ (1 * (model Δ h).Cc 0 * 1ᴴ)) =
        xxzWeight Δ 0 • (spinOneSz 0 ⊗ₖ spinOneSz 0)
      rw [hCc0]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_Xtilde]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp [spinOneSz, xxzWeight, kroneckerMap_apply]
    · change -((rot1 * (model Δ h).Cc 1 * rot1ᴴ) ⊗ₖ (1 * (model Δ h).Cc 1 * 1ᴴ)) =
        xxzWeight Δ 1 • (spinOneSz 1 ⊗ₖ spinOneSz 1)
      rw [hCc1]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_Atilde]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp only [spinOneSz, xxzWeight, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
        kroneckerMap_apply, Matrix.cons_val_one, Matrix.cons_val_zero, one_mul]
      linear_combination
        (((Real.sqrt (1 / 2) : ℝ) : ℂ) * (Atilde.map Complex.ofReal a c) *
          (((Real.sqrt (1 / 2) : ℝ) : ℂ) * (Atilde.map Complex.ofReal b d))) *
          Complex.I_sq.symm
    · change -((rot1 * (model Δ h).Cc 2 * rot1ᴴ) ⊗ₖ (1 * (model Δ h).Cc 2 * 1ᴴ)) =
        xxzWeight Δ 2 • (spinOneSz 2 ⊗ₖ spinOneSz 2)
      rw [hCc2]
      simp only [Matrix.one_mul, Matrix.mul_one, conjTranspose_one, Matrix.mul_smul,
        Matrix.smul_mul, rot1_conj_SzMat]
      ext ⟨a, b⟩ ⟨c, d⟩
      simp only [spinOneSz, xxzWeight, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
        kroneckerMap_apply, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
      linear_combination (SzMat.map Complex.ofReal a c * SzMat.map Complex.ofReal b d) * hsqΔ

private theorem rotated_site (Δ h : ℝ) (L : ℕ) (j : Fin L) :
    rotation L j * (model Δ h).oc * (rotation L j)ᴴ =
      (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ)) • spinOneSz 2 := by
  have hoc : (model Δ h).oc = (-(h : ℂ)) • SzMat.map Complex.ofReal := by
    ext i j; simp [RPRing.oc, model]
  rw [hoc]
  unfold rotation
  split_ifs with hj
  · rw [hj.neg_one_pow, Matrix.mul_smul, Matrix.smul_mul, rot1_conj_SzMat]
    ext i k
    simp [spinOneSz]
  · rw [(Nat.not_odd_iff_even.1 hj).neg_one_pow]
    ext i k
    simp [spinOneSz]

/-- **The sublattice rotation.** On every even ring `L`, the physical spin-1 XXZ staggered-field
Hamiltonian equals the rotated 1-site RP Hamiltonian conjugated by `e^{iπ Sʸ}` on odd sites. -/
theorem physicalHamiltonian_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian Δ h L =
      piTensor (rotation L) * (model Δ h).hamiltonian L *
        piTensor (fun i ↦ (rotation L i)ᴴ) := by
  rw [(model Δ h).conj_hamiltonian _ (rotation_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    rw [(model Δ h).Dc_eq_of_refl rfl, rotated_bond hΔ]
    unfold rotation
    have hrot := odd_finRotate_iff hL j
    by_cases hj : Odd (j : ℕ)
    · right
      exact ⟨ite_eq_left hj, ite_eq_right (by rw [hrot]; exact not_not.mpr hj)⟩
    · left
      exact ⟨ite_eq_right hj, ite_eq_left (hrot.mpr hj)⟩
  · exact Finset.sum_congr rfl fun j _ ↦ by rw [rotated_site]

/-- On every even ring `L`, the physical spin-1 XXZ staggered-field chain and the rotated 1-site
`model Δ h` have the exact same spectrum. -/
theorem physicalSpectrum_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum Δ h L = (model Δ h).spectrum L :=
  (model Δ h).eigenvalues_eq_spectrum _ (rotation_mul_conjTranspose L) _
    (physicalHamiltonian_eq hΔ h hL)

end Leaderboard.Models.SpinOneXXZStaggeredField
