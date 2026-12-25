/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Ring.Conjugation

/-!
# The spin-one Heisenberg chain in a staggered magnetic field

`H_L = ∑ⱼ Sⱼ · Sⱼ₊₁ - h ∑ⱼ (-1)ʲ Sᶻⱼ` on a periodic ring of `L` spin-1 sites, in the `Sᶻ` basis
`(|+1⟩, |0⟩, |-1⟩)`.

Conjugating every odd site by the real symmetric involution `rot = e^{iπ Sʸ} = antidiag(1, -1, 1)`
maps the staggered field to the uniform real symmetric on-site term `-h Sᶻ` and every bond to
`-(Sˣ ⊗ Sˣ + (iSʸ) ⊗ (iSʸ) + Sᶻ ⊗ Sᶻ)`: minus a sum of squares of real symmetric/antisymmetric
tensor products (`model h`). On an even ring, `physicalHamiltonian h L` is unitarily equivalent
to `(model h).hamiltonian L` (`physicalHamiltonian_eq`), so the two have the same spectrum
(`physicalSpectrum_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneStaggeredField

open CertifiedGaps

/-- Real integer matrix `x = √2 Sˣ` in the `Sᶻ` basis. -/
def matX : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; 1, 0, 1; 0, 1, 0]

/-- Real antisymmetric integer matrix `a = √2 i Sʸ` in the `Sᶻ` basis. -/
def matA : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; -1, 0, 1; 0, -1, 0]

/-- Real diagonal spin-1 matrix `Sᶻ = diag(1, 0, -1)`. -/
def matZ : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, 0, 0; 0, 0, -1]

/-- `matX` is symmetric. -/
theorem matX_transpose : matXᵀ = matX := by
  ext i j; fin_cases i <;> fin_cases j <;> rfl

/-- `matA` is antisymmetric. -/
theorem matA_transpose : matAᵀ = -matA := by
  ext i j; fin_cases i <;> fin_cases j <;> norm_num [matA]

/-- `matZ` is symmetric. -/
theorem matZ_transpose : matZᵀ = matZ := by
  ext i j; fin_cases i <;> fin_cases j <;> rfl

/-- The rotated spin-1 staggered-field chain as a reflection-positive ring (`F = I`). -/
noncomputable def model (h : ℝ) : RPRing (Fin 3) (Fin 3) where
  C := ![(1 / √2) • matX, (1 / √2) • matA, matZ]
  o := -h • matZ
  C_symm α := by
    fin_cases α
    · exact transpose_smul_eq_or _ (.inl matX_transpose)
    · exact transpose_smul_eq_or _ (.inr matA_transpose)
    · exact .inl matZ_transpose
  o_symm := by
    rw [transpose_smul, matZ_transpose]

/-- Complex spin-1 matrices `Sˣ, Sʸ, Sᶻ` in the `Sᶻ` basis `(|+1⟩, |0⟩, |-1⟩)`. -/
noncomputable def spinOne : Fin 3 → Matrix (Fin 3) (Fin 3) ℂ :=
  ![((1 / √2 : ℝ) : ℂ) • matX.map (↑),
    (-Complex.I * ((1 / √2 : ℝ) : ℂ)) • matA.map (↑),
    matZ.map (↑)]

/-- Every spin-1 generator is Hermitian. -/
theorem spinOne_isHermitian (α : Fin 3) : (spinOne α).IsHermitian := by
  fin_cases α <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    simp [spinOne, matX, matA, matZ, conjTranspose_apply]

/-- The physical spin-1 Heisenberg chain in a staggered field,
`∑ⱼ Sⱼ · Sⱼ₊₁ - h ∑ⱼ (-1)ʲ Sᶻⱼ`. -/
noncomputable def physicalHamiltonian (h : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  ∑ j : Fin L, ∑ α, bondOp j (finRotate L j) (spinOne α ⊗ₖ spinOne α) +
    ∑ j : Fin L, siteOp j (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ) • spinOne 2)

/-- The physical Hamiltonian is Hermitian. -/
theorem physicalHamiltonian_isHermitian (h : ℝ) (L : ℕ) :
    (physicalHamiltonian h L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (spinOne α ⊗ₖ spinOne α)ᴴ = _
    rw [conjTranspose_kronecker, (spinOne_isHermitian α).eq]
  · change (_ • spinOne 2)ᴴ = _
    rw [conjTranspose_smul, (spinOne_isHermitian 2).eq, Complex.star_def, Complex.conj_ofReal]

/-- The spectrum of the physical spin-1 staggered-field chain with multiplicity. -/
noncomputable def physicalSpectrum (h : ℝ) (L : ℕ) : (Fin L → Fin 3) → ℝ :=
  (physicalHamiltonian_isHermitian h L).eigenvalues

/-- Exact sublattice `π`-rotation `e^{iπ Sʸ} = antidiag(1, -1, 1)` over `ℂ`. -/
def rot : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 1; 0, -1, 0; 1, 0, 0]

/-- `rot` is unitary (`rot * rotᴴ = 1`). -/
theorem rot_mul_conjTranspose : rot * rotᴴ = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot, Matrix.mul_apply, Fin.sum_univ_three, conjTranspose_apply]

/-- `rot` conjugated on `matX`, `matA`, `matZ`. -/
theorem rot_conj_matX : rot * matX.map (↑) * rotᴴ = -(matX.map (↑)) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot, matX, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three,
      conjTranspose_apply]

theorem rot_conj_matA : rot * matA.map (↑) * rotᴴ = matA.map (↑) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot, matA, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three,
      conjTranspose_apply]

theorem rot_conj_matZ : rot * matZ.map (↑) * rotᴴ = -(matZ.map (↑)) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [rot, matZ, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_three,
      conjTranspose_apply]

/-- `rot` on the odd sites. -/
def rotation (L : ℕ) (i : Fin L) : Matrix (Fin 3) (Fin 3) ℂ :=
  if Odd (i : ℕ) then rot else 1

/-- The site rotation is unitary. -/
theorem rotation_mul_conjTranspose (L : ℕ) (i : Fin L) : rotation L i * (rotation L i)ᴴ = 1 := by
  unfold rotation; split_ifs
  · exact rot_mul_conjTranspose
  · simp

/-- The rotated bond factor in either orientation equals `S_α ⊗ S_α`. -/
theorem rotated_bond (h : ℝ) (α : Fin 3) {x y : Matrix (Fin 3) (Fin 3) ℂ}
    (hxy : (x = 1 ∧ y = rot) ∨ (x = rot ∧ y = 1)) :
    -((x * (model h).Cc α * xᴴ) ⊗ₖ (y * (model h).Cc α * yᴴ)) = spinOne α ⊗ₖ spinOne α := by
  have h0 : (model h).Cc 0 = ((1 / √2 : ℝ) : ℂ) • matX.map (↑) := by
    ext i j; simp [RPRing.Cc, model]
  have h1 : (model h).Cc 1 = ((1 / √2 : ℝ) : ℂ) • matA.map (↑) := by
    ext i j; simp [RPRing.Cc, model]
  have h2 : (model h).Cc 2 = matZ.map (↑) := by
    ext i j; simp [RPRing.Cc, model]
  have hs1 : spinOne 1 = (-Complex.I * ((1 / √2 : ℝ) : ℂ)) • matA.map (↑) := by
    ext i j; simp [spinOne]
  have hnegL : ∀ A B : Matrix (Fin 3) (Fin 3) ℂ, (-A) ⊗ₖ B = -(A ⊗ₖ B) := fun A B ↦ by
    ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply]
  have hnegR : ∀ A B : Matrix (Fin 3) (Fin 3) ℂ, A ⊗ₖ (-B) = -(A ⊗ₖ B) := fun A B ↦ by
    ext ⟨a, b⟩ ⟨c, e⟩; simp [kroneckerMap_apply]
  rcases hxy with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;>
  · fin_cases α
    · simp only [Fin.zero_eta, h0, spinOne, Matrix.cons_val_zero, Matrix.one_mul, Matrix.mul_one,
        conjTranspose_one, Matrix.mul_smul, Matrix.smul_mul, rot_conj_matX, smul_neg,
        Matrix.smul_kronecker, Matrix.kronecker_smul, hnegL, hnegR, neg_neg]
    · simp only [Fin.mk_one, h1, hs1, Matrix.one_mul,
        Matrix.mul_one, conjTranspose_one, Matrix.mul_smul, Matrix.smul_mul, rot_conj_matA,
        Matrix.smul_kronecker, Matrix.kronecker_smul, smul_smul, ← neg_smul]
      congr 1
      have hI : (-Complex.I) * (-Complex.I) = (-1 : ℂ) := by
        rw [neg_mul_neg, Complex.I_mul_I]
      calc -(((1 / √2 : ℝ) : ℂ) * ((1 / √2 : ℝ) : ℂ))
          = ((-Complex.I) * (-Complex.I)) * (((1 / √2 : ℝ) : ℂ) * ((1 / √2 : ℝ) : ℂ)) := by
              rw [hI]; ring
        _ = (-Complex.I * ((1 / √2 : ℝ) : ℂ)) * (-Complex.I * ((1 / √2 : ℝ) : ℂ)) := by ring
    · simp only [Fin.reduceFinMk, h2, spinOne, Matrix.cons_val_two, Matrix.tail_cons,
        Matrix.head_cons, Matrix.one_mul, Matrix.mul_one, conjTranspose_one, rot_conj_matZ,
        hnegL, hnegR, neg_neg]

/-- The rotated on-site term at site `j` is `-h (-1)ʲ Sᶻ`. -/
theorem rotated_site (h : ℝ) (L : ℕ) (j : Fin L) :
    rotation L j * (model h).oc * (rotation L j)ᴴ =
      (((-h * (-1) ^ (j : ℕ) : ℝ) : ℂ)) • spinOne 2 := by
  have hoc : (model h).oc = ((-h : ℝ) : ℂ) • matZ.map (↑) := by
    ext i j; simp [RPRing.oc, model]
  have hs2 : spinOne 2 = matZ.map (↑) := by
    ext i j; simp [spinOne]
  unfold rotation
  rw [hoc, hs2]
  split_ifs with hj
  · rw [hj.neg_one_pow, Matrix.mul_smul, Matrix.smul_mul, rot_conj_matZ, smul_neg, ← neg_smul]
    congr 1; push_cast; ring
  · rw [(Nat.not_odd_iff_even.1 hj).neg_one_pow, Matrix.one_mul, conjTranspose_one,
      Matrix.mul_one]
    congr 1; push_cast; ring

/-- On an even ring, `physicalHamiltonian h L` is `(model h).hamiltonian L` conjugated by
`e^{iπ Sʸ}` on the odd sites. -/
theorem physicalHamiltonian_eq (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian h L = piTensor (rotation L) * (model h).hamiltonian L *
      piTensor (fun i ↦ (rotation L i)ᴴ) := by
  rw [(model h).conj_hamiltonian _ (rotation_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    rw [(model h).Dc_eq_of_refl rfl, rotated_bond]
    unfold rotation
    have hrot : Odd ((finRotate L j : Fin L) : ℕ) ↔ ¬Odd (j : ℕ) := by
      rcases hL with ⟨k, rfl⟩
      cases k with
      | zero => exact Fin.elim0 j
      | succ m =>
        have hlt : j.val < m + 1 + (m + 1) := j.isLt
        have h1 : (1 : Fin (m + 1 + (m + 1))).val = 1 :=
          Nat.mod_eq_of_lt (show (1 : ℕ) < m + 1 + (m + 1) by omega)
        simp only [finRotate_apply, Nat.odd_iff, Fin.val_add, h1]
        by_cases hlast : j.val + 1 < m + 1 + (m + 1)
        · rw [Nat.mod_eq_of_lt hlast]; omega
        · have heq : j.val + 1 = m + 1 + (m + 1) := by omega
          rw [heq, Nat.mod_self]; omega
    by_cases hj : Odd (j : ℕ)
    · right; exact ⟨ite_eq_left hj, ite_eq_right (by rw [hrot]; exact not_not.mpr hj)⟩
    · left; exact ⟨ite_eq_right hj, ite_eq_left (hrot.mpr hj)⟩
  · exact Finset.sum_congr rfl fun j _ ↦ by rw [rotated_site]

/-- On an even ring the physical and rotated spin-1 staggered-field chains have the same
spectrum. -/
theorem physicalSpectrum_eq (h : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum h L = (model h).spectrum L :=
  (model h).eigenvalues_eq_spectrum _ (rotation_mul_conjTranspose L) _ (physicalHamiltonian_eq h hL)

end Leaderboard.Models.SpinOneStaggeredField
