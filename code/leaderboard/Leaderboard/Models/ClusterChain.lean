/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Ring.Conjugation
public import CertifiedGaps.Local.Pauli
public import CertifiedGaps.Local.CellSwap

/-!
# The cluster chain in a transverse field

`H = -∑ⱼ Zⱼ₋₁ Xⱼ Zⱼ₊₁ - g ∑ⱼ Xⱼ` (Pauli matrices) on a periodic ring of `2L` spin-1/2 sites,
grouped into `L` two-site cells `(2c, 2c + 1)` with local space `Fin 2 × Fin 2`. Between
neighboring cells `(c, c + 1)`, the bond is
`physBond = -((1 ⊗ Z) ⊗ (X ⊗ Z) + (Z ⊗ X) ⊗ (Z ⊗ 1))` and the cell term is
`physOnsite g = -g (X ⊗ 1 + 1 ⊗ X)`.

On every even ring of `L` cells, conjugating the reflection-positive ring `model g` (with real
symmetric bond factors `C₀ = 1 ⊗ X`, `C₁ = X ⊗ Z`, internal cell reflection `cellSwap`, and
on-site term `o = -g (Z ⊗ 1 + 1 ⊗ Z)`) by the alternating real orthogonal cell frame
`W_even = (H ⊗ H) / 2` on even cells and `W_odd = W_even * CZ * cellSwap` on odd cells yields
`physicalHamiltonian g L` (`physicalHamiltonian_eq`). Thus the physical and rotated rings share
the same spectrum (`physicalSpectrum_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.ClusterChain

open CertifiedGaps

/-- The rotated cluster chain as a reflection-positive ring of two-site cells (`Fin 2 × Fin 2`),
with real symmetric bond factors `1 ⊗ X` and `X ⊗ Z` and internal reflection `cellSwap`. -/
noncomputable def model (g : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2) where
  C := ![1 ⊗ₖ pauliX, pauliX ⊗ₖ pauliZ]
  o := -g • (pauliZ ⊗ₖ 1 + 1 ⊗ₖ pauliZ)
  C_symm α := by
    left
    fin_cases α <;> simp [← kroneckerMap_transpose, pauliX_transpose, pauliZ_transpose]
  o_symm := by
    simp [transpose_smul, transpose_add, ← kroneckerMap_transpose, pauliZ_transpose]
  refl := cellSwap
  refl_symm := cellSwap_transpose
  refl_sq := cellSwap_mul_cellSwap
  refl_o := by
    rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.add_mul,
      cellSwap_mul_kronecker_mul_cellSwap, cellSwap_mul_kronecker_mul_cellSwap, add_comm]

/-- Pauli `X` as a complex matrix. -/
def X : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]

/-- Pauli `Z` as a complex matrix. -/
def Z : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

/-- Unnormalized Hadamard matrix `[[1, 1], [1, -1]]`. -/
def H2 : Matrix (Fin 2) (Fin 2) ℂ := !![1, 1; 1, -1]

/-- Even-cell unitary `W_even = (H ⊗ H) / 2`. -/
noncomputable def Weven : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  ((1 / 2 : ℝ) : ℂ) • (H2 ⊗ₖ H2)

/-- Two-qubit controlled-`Z` gate `diag(1, 1, 1, -1)`. -/
def CZ : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  of fun x y ↦ if x = y then (if x = (1, 1) then -1 else 1) else 0

/-- Cell swap as a complex matrix. -/
def F : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := cellSwap.map (↑)

/-- Odd-cell unitary `W_odd = W_even * CZ * F`. -/
noncomputable def Wodd : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := Weven * CZ * F

/-- Alternating cell frame on a ring of `L` cells: `W_even` on even cells, `W_odd` on odd cells. -/
noncomputable def cellFrame (L : ℕ) (i : Fin L) : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  if Odd (i : ℕ) then Wodd else Weven

/-- The physical cluster bond `-((1 ⊗ Z) ⊗ (X ⊗ Z) + (Z ⊗ X) ⊗ (Z ⊗ 1))` between adjacent cells. -/
def physBond : Matrix ((Fin 2 × Fin 2) × (Fin 2 × Fin 2))
    ((Fin 2 × Fin 2) × (Fin 2 × Fin 2)) ℂ :=
  -(((1 ⊗ₖ Z) ⊗ₖ (X ⊗ₖ Z)) + ((Z ⊗ₖ X) ⊗ₖ (Z ⊗ₖ 1)))

/-- The physical on-site transverse-field term `-g (X ⊗ 1 + 1 ⊗ X)` on a two-site cell. -/
noncomputable def physOnsite (g : ℝ) : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  ((-g : ℝ) : ℂ) • (X ⊗ₖ 1 + 1 ⊗ₖ X)

/-- The physical cluster chain `H = -∑ⱼ Zⱼ₋₁ Xⱼ Zⱼ₊₁ - g ∑ⱼ Xⱼ` on `L` two-site cells. -/
noncomputable def physicalHamiltonian (g : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, bondOp j (finRotate L j) physBond + ∑ j : Fin L, siteOp j (physOnsite g)

theorem X_isHermitian : X.IsHermitian := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [X]

theorem Z_isHermitian : Z.IsHermitian := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [Z]

/-- The physical cluster-chain Hamiltonian is Hermitian. -/
theorem physicalHamiltonian_isHermitian (g : ℝ) (L : ℕ) :
    (physicalHamiltonian g L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ bondOp_isHermitian j _ ?_).add
    (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change physBondᴴ = physBond
    simp [physBond, conjTranspose_neg, conjTranspose_add, conjTranspose_kronecker,
      X_isHermitian.eq, Z_isHermitian.eq]
  · change (physOnsite g)ᴴ = physOnsite g
    simp [physOnsite, conjTranspose_smul, conjTranspose_add, conjTranspose_kronecker,
      X_isHermitian.eq]

/-- The spectrum of the physical cluster chain on `L` two-site cells, with multiplicity. -/
noncomputable def physicalSpectrum (g : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian g L).eigenvalues

private theorem Weven_mul_conjTranspose : Weven * Wevenᴴ = 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Wodd_mul_conjTranspose : Wodd * Woddᴴ = 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem cellFrame_unitary (L : ℕ) (i : Fin L) :
    cellFrame L i * (cellFrame L i)ᴴ = 1 := by
  unfold cellFrame; split_ifs
  · exact Wodd_mul_conjTranspose
  · exact Weven_mul_conjTranspose

private theorem Cc_zero (g : ℝ) : (model g).Cc 0 = 1 ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.Cc, model, pauliX, X, kroneckerMap_apply]

private theorem Cc_one (g : ℝ) : (model g).Cc 1 = X ⊗ₖ Z := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.Cc, model, pauliX, pauliZ, X, Z, kroneckerMap_apply]

private theorem Dc_zero (g : ℝ) : (model g).Dc 0 = X ⊗ₖ 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.Dc, RPRing.Rc, RPRing.Cc, model, cellSwap, pauliX, X,
      Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply]

private theorem Dc_one (g : ℝ) : (model g).Dc 1 = Z ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.Dc, RPRing.Rc, RPRing.Cc, model, cellSwap, pauliX, pauliZ, X, Z,
      Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply]

private theorem oc_eq (g : ℝ) : (model g).oc = ((-g : ℝ) : ℂ) • (Z ⊗ₖ 1 + 1 ⊗ₖ Z) := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [RPRing.oc, model, pauliZ, Z, kroneckerMap_apply] <;> ring

private theorem Weven_conj_IX : Weven * (1 ⊗ₖ X) * Wevenᴴ = 1 ⊗ₖ Z := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, X, Z, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Weven_conj_XI : Weven * (X ⊗ₖ 1) * Wevenᴴ = Z ⊗ₖ 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, X, Z, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Weven_conj_XZ : Weven * (X ⊗ₖ Z) * Wevenᴴ = Z ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, X, Z, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Weven_conj_ZX : Weven * (Z ⊗ₖ X) * Wevenᴴ = X ⊗ₖ Z := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, X, Z, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Wodd_conj_IX : Wodd * (1 ⊗ₖ X) * Woddᴴ = Z ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, X, Z, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem Wodd_conj_XI : Wodd * (X ⊗ₖ 1) * Woddᴴ = X ⊗ₖ Z := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, X, Z, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem Wodd_conj_XZ : Wodd * (X ⊗ₖ Z) * Woddᴴ = 1 ⊗ₖ Z := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, X, Z, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem Wodd_conj_ZX : Wodd * (Z ⊗ₖ X) * Woddᴴ = Z ⊗ₖ 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, X, Z, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem Weven_conj_Zsum : Weven * (Z ⊗ₖ 1 + 1 ⊗ₖ Z) * Wevenᴴ = X ⊗ₖ 1 + 1 ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Weven, H2, X, Z, Matrix.mul_apply, Fintype.sum_prod_type, kroneckerMap_apply] <;> norm_num

private theorem Wodd_conj_Zsum : Wodd * (Z ⊗ₖ 1 + 1 ⊗ₖ Z) * Woddᴴ = X ⊗ₖ 1 + 1 ⊗ₖ X := by
  ext ⟨a, b⟩ ⟨c, e⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [Wodd, Weven, H2, CZ, F, cellSwap, X, Z, Matrix.mul_apply, Fintype.sum_prod_type,
      kroneckerMap_apply] <;> norm_num

private theorem rotated_site (g : ℝ) (L : ℕ) (j : Fin L) :
    cellFrame L j * (model g).oc * (cellFrame L j)ᴴ = physOnsite g := by
  rw [oc_eq, physOnsite, Matrix.mul_smul, Matrix.smul_mul]
  congr 1
  unfold cellFrame; split_ifs
  · exact Wodd_conj_Zsum
  · exact Weven_conj_Zsum

private theorem rotated_bond_sum (g : ℝ) {x y : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ}
    (hxy : (x = Weven ∧ y = Wodd) ∨ (x = Wodd ∧ y = Weven)) :
    ∑ α : Fin 2, -((x * (model g).Cc α * xᴴ) ⊗ₖ (y * (model g).Dc α * yᴴ)) = physBond := by
  rw [Fin.sum_univ_two, Cc_zero, Dc_zero, Cc_one, Dc_one, physBond]
  rcases hxy with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · rw [Weven_conj_IX, Wodd_conj_XI, Weven_conj_XZ, Wodd_conj_ZX, ← neg_add]
  · rw [Wodd_conj_IX, Weven_conj_XI, Wodd_conj_XZ, Weven_conj_ZX, ← neg_add, add_comm]

/-- **The alternating cell frame.** On every even ring of `L` two-site cells, conjugating the
reflection-positive model by `cellFrame L` yields the physical cluster-chain Hamiltonian. -/
theorem physicalHamiltonian_eq (g : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian g L = piTensor (cellFrame L) * (model g).hamiltonian L *
      piTensor (fun i ↦ (cellFrame L i)ᴴ) := by
  rw [(model g).conj_hamiltonian _ (cellFrame_unitary L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [← bondOp_sum, rotated_bond_sum]
    unfold cellFrame
    have := odd_finRotate_iff hL j
    by_cases hj : Odd (j : ℕ)
    · right; exact ⟨ite_eq_left hj, ite_eq_right (by rw [this]; exact not_not.mpr hj)⟩
    · left; exact ⟨ite_eq_right hj, ite_eq_left (this.mpr hj)⟩
  · exact Finset.sum_congr rfl fun j _ ↦ by rw [rotated_site]

/-- On every even ring of `L` two-site cells, the physical cluster chain and the
reflection-positive model have the same spectrum with multiplicity. -/
theorem physicalSpectrum_eq (g : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum g L = (model g).spectrum L :=
  (model g).eigenvalues_eq_spectrum _ (cellFrame_unitary L) _ (physicalHamiltonian_eq g hL)

end Leaderboard.Models.ClusterChain
