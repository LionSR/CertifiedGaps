/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.Models.XXZLadder

/-!
# The Kondo necklace in the rotated and physical frames

`physicalHamiltonian D J L` is the periodic Kondo necklace on `L` cells, a cell being a chain spin
`t` and a local moment `S`, both spin-1/2:
`H_L = ∑_j (tˣtˣ + tʸtʸ + D tᶻtᶻ)_{j,j+1} + J ∑_j S_j · t_j`, for `D ≥ 0` and any real `J`.
`D = 0` is the original (XY) model and `D = 1` the SU(2) one. The proof is that of the XXZ ladder
with one leg only and an isotropic rung.
-/

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.KondoNecklace

open CertifiedGaps CertifiedGaps.SpinHalf CertifiedGaps.HeisenbergLadder
open Leaderboard.Models.XXZLadder (anisoWeight anisoFactor anisoFactor_mul_self_complex)

/-- The rotated Kondo necklace as a reflection-positive ring: only chain spins couple cells. -/
noncomputable def model (D J : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 3) where
  C := fun k ↦ anisoFactor D k • (P k ⊗ₖ 1)
  o := -J • XXZLadder.rungExchange 1
  C_symm k := by
    rcases transpose_kronecker_eq_or (P_symm k) (.inl (transpose_one (n := Fin 2) (α := ℝ)))
      with h | h
    · left; rw [transpose_smul, h]
    · right; rw [transpose_smul, h, smul_neg]
  o_symm := by rw [transpose_smul, XXZLadder.rungExchange_transpose]

/-- The physical Kondo necklace on a periodic ring of `L` cells. -/
noncomputable def physicalHamiltonian (D J : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, ∑ k : Fin 3,
      bondOp j (finRotate L j) (((anisoWeight D k : ℝ) : ℂ) • (legS (0, k) ⊗ₖ legS (0, k))) +
    ∑ j : Fin L, siteOp j ((J : ℂ) • ∑ k : Fin 3, spinHalf k ⊗ₖ spinHalf k)

theorem physicalHamiltonian_isHermitian (D J : ℝ) (L : ℕ) :
    (physicalHamiltonian D J L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun k _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (_ • (legS (0, k) ⊗ₖ legS (0, k)))ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, (legS_isHermitian (0, k)).eq,
      Complex.star_def, Complex.conj_ofReal]
  · change (_ • _)ᴴ = _
    rw [conjTranspose_smul, conjTranspose_sum, Complex.star_def, Complex.conj_ofReal]
    congr 1
    refine Finset.sum_congr rfl fun k _ ↦ ?_
    rw [conjTranspose_kronecker, (spinHalf_isHermitian k).eq]

/-- The spectrum of the physical Kondo necklace with multiplicity. -/
noncomputable def physicalSpectrum (D J : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian D J L).eigenvalues

theorem Cc_eq (D J : ℝ) (k : Fin 3) :
    (model D J).Cc k = ((anisoFactor D k : ℝ) : ℂ) • (c k • legS (0, k)) := by
  have h : (model D J).Cc k = ((anisoFactor D k : ℝ) : ℂ) • (Pc k ⊗ₖ 1) := by
    unfold RPRing.Cc
    simp only [model]
    ext ⟨a, b⟩ ⟨c', e⟩
    by_cases hbe : b = e <;> simp [Pc, kroneckerMap_apply, one_apply, hbe]
  rw [h, legS, ite_eq_left rfl, Pc_eq]
  simp [smul_kronecker]

theorem oc_eq (D J : ℝ) :
    (model D J).oc = ((-J : ℝ) : ℂ) • ∑ k : Fin 3, Pc k ⊗ₖ Pc k := by
  have h : (model D J).oc = (XXZLadder.model 1 J).oc := rfl
  rw [h, XXZLadder.oc_eq]
  congr 1
  refine Finset.sum_congr rfl fun k _ ↦ ?_
  have hw : XXZLadder.anisoWeight 1 k = 1 := by fin_cases k <;> simp [XXZLadder.anisoWeight]
  rw [hw, Complex.ofReal_one, one_smul]

/-- For `D ≥ 0` and even `L`, the physical Kondo necklace is `model D J` conjugated by the
checkerboard rotation `HeisenbergLadder.rungRot L`. -/
theorem physicalHamiltonian_eq {D : ℝ} (hD : 0 ≤ D) (J : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian D J L =
      piTensor (rungRot L) * (model D J).hamiltonian L *
        piTensor (fun i ↦ (rungRot L i)ᴴ) := by
  rw [(model D J).conj_hamiltonian _ (rungRot_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun k _ ↦ ?_
    have hconj : ∀ i : Fin L,
        rungRot L i * (model D J).Cc k * (rungRot L i)ᴴ =
          ((anisoFactor D k : ℝ) : ℂ) • ((sign L i (0, k) * c k) • legS (0, k)) := by
      intro i
      rw [Cc_eq, Matrix.mul_smul, Matrix.smul_mul]
      exact congrArg _ (conj_legS L i (0, k))
    rw [(model D J).Dc_eq_of_refl rfl, hconj j, hconj (finRotate L j)]
    congr 1
    rw [smul_kronecker, kronecker_smul, smul_kronecker, kronecker_smul,
      smul_smul, smul_smul, smul_smul, ← neg_smul]
    congr 1
    have h1 : -(sign L j (0, k) * c k * (sign L (finRotate L j) (0, k) * c k)) = 1 := by
      linear_combination (-(c k ^ 2)) * sign_mul_sign hL j (0, k) + neg_s_mul_c_sq k
    have h2 := anisoFactor_mul_self_complex hD k
    linear_combination (-1 : ℂ) * h2 -
      ((anisoFactor D k : ℝ) : ℂ) * ((anisoFactor D k : ℝ) : ℂ) * h1
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [oc_eq]
    congr 1
    rw [Matrix.mul_smul, Matrix.smul_mul, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum,
      Finset.smul_sum]
    refine Finset.sum_congr rfl fun k _ ↦ ?_
    have hk : rungRot L j * (Pc k ⊗ₖ Pc k) * (rungRot L j)ᴴ = s k • (Pc k ⊗ₖ Pc k) := by
      unfold rungRot
      split_ifs <;> rw [kronecker_conj, rot_conj_Pc] <;>
        simp [smul_kronecker, kronecker_smul]
    rw [hk, Pc_eq]
    simp only [smul_kronecker, kronecker_smul, smul_smul]
    congr 1
    push_cast
    linear_combination (-(J : ℂ)) * neg_s_mul_c_sq k

/-- On an even ring, the physical and rotated Kondo necklaces have the same spectrum. -/
theorem physicalSpectrum_eq {D : ℝ} (hD : 0 ≤ D) (J : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum D J L = (model D J).spectrum L :=
  (model D J).eigenvalues_eq_spectrum _ (rungRot_mul_conjTranspose L) _
    (physicalHamiltonian_eq hD J hL)

end Leaderboard.Models.KondoNecklace
