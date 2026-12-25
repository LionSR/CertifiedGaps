/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Models.HeisenbergLadderPhysical

/-!
# The two-leg spin-1/2 XXZ ladder in the rotated and physical frames

`physicalHamiltonian Δ J⊥ L` is the periodic two-leg spin-1/2 XXZ ladder on `L` rungs (`2L` spins),
`H_L = ∑_{legs} (SˣSˣ + SʸSʸ + Δ SᶻSᶻ) + J⊥ ∑_{rungs} (SˣSˣ + SʸSʸ + Δ SᶻSᶻ)`, for `Δ ≥ 0`.
On an even ring of rungs, conjugating by the checkerboard sublattice rotation
`U = ∏_{i ∈ B} e^{iπSʸᵢ}` (`HeisenbergLadder.rungRot`) maps `model Δ J⊥` (a reflection-positive
ring of rungs with `RPRing` factors `w_k (P_k ⊗ 1)` and `w_k (1 ⊗ P_k)` where `w = (1, 1, √Δ)`)
unitarily onto `physicalHamiltonian Δ J⊥ L` (`physicalHamiltonian_eq`, `physicalSpectrum_eq`).

## Main results

* `Leaderboard.Models.XXZLadder.model`: the rotated two-leg XXZ ladder as an `RPRing`.
* `Leaderboard.Models.XXZLadder.physicalSpectrum`: the eigenvalues of the physical two-leg XXZ
  ladder with multiplicity.
* `Leaderboard.Models.XXZLadder.physicalSpectrum_eq`: on an even ring, `physicalSpectrum Δ J⊥ L`
  equals `(model Δ J⊥).spectrum L` whenever `0 ≤ Δ`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.XXZLadder

open CertifiedGaps CertifiedGaps.SpinHalf CertifiedGaps.HeisenbergLadder

/-- XXZ anisotropy weights `(1, 1, Δ)` on the `(x, y, z)` spin components. -/
def anisoWeight (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Δ]

/-- Square-root bond factor weights `(1, 1, √Δ)` on the `(x, y, z)` spin components. -/
noncomputable def anisoFactor (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Real.sqrt Δ]

theorem anisoFactor_mul_self {Δ : ℝ} (hΔ : 0 ≤ Δ) (k : Fin 3) :
    anisoFactor Δ k * anisoFactor Δ k = anisoWeight Δ k := by
  fin_cases k
  · simp [anisoFactor, anisoWeight]
  · simp [anisoFactor, anisoWeight]
  · simp [anisoFactor, anisoWeight, Real.mul_self_sqrt hΔ]

theorem anisoFactor_mul_self_complex {Δ : ℝ} (hΔ : 0 ≤ Δ) (k : Fin 3) :
    (anisoFactor Δ k : ℂ) * (anisoFactor Δ k : ℂ) = (anisoWeight Δ k : ℂ) := by
  rw [← Complex.ofReal_mul, anisoFactor_mul_self hΔ k]

/-- The rotated rung XXZ exchange `Sˣ⊗Sˣ + (iSʸ)⊗(iSʸ) + Δ Sᶻ⊗Sᶻ`. -/
noncomputable def rungExchange (Δ : ℝ) : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ :=
  ∑ k : Fin 3, anisoWeight Δ k • (P k ⊗ₖ P k)

theorem rungExchange_transpose (Δ : ℝ) : (rungExchange Δ)ᵀ = rungExchange Δ := by
  unfold rungExchange
  rw [transpose_sum]
  refine Finset.sum_congr rfl fun k _ ↦ ?_
  rw [transpose_smul, ← kroneckerMap_transpose]
  rcases P_symm k with hk | hk <;> rw [hk]
  ext ⟨a, b⟩ ⟨c', e⟩
  simp [kroneckerMap_apply]

/-- The rotated two-leg spin-1/2 XXZ ladder as a reflection-positive ring of rungs. -/
noncomputable def model (Δ Jperp : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2 × Fin 3) where
  C := fun α ↦ anisoFactor Δ α.2 • (if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2)
  o := -Jperp • rungExchange Δ
  C_symm α := by
    have hbase : ((if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2) :
        Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ)ᵀ =
        (if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2) ∨
        ((if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2) :
        Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ)ᵀ =
        -(if α.1 = 0 then P α.2 ⊗ₖ 1 else 1 ⊗ₖ P α.2) := by
      split_ifs
      · exact transpose_kronecker_eq_or (P_symm _) (.inl transpose_one)
      · exact transpose_kronecker_eq_or (.inl transpose_one) (P_symm _)
    rcases hbase with h | h
    · left; rw [transpose_smul, h]
    · right; rw [transpose_smul, h, smul_neg]
  o_symm := by rw [transpose_smul, rungExchange_transpose]

/-- The physical two-leg spin-1/2 XXZ ladder on a periodic ring of `L` rungs. -/
noncomputable def physicalHamiltonian (Δ Jperp : ℝ) (L : ℕ) :
    Matrix (Fin L → Fin 2 × Fin 2) (Fin L → Fin 2 × Fin 2) ℂ :=
  ∑ j : Fin L, ∑ α : Fin 2 × Fin 3,
      bondOp j (finRotate L j) (((anisoWeight Δ α.2 : ℝ) : ℂ) • (legS α ⊗ₖ legS α)) +
    ∑ j : Fin L, siteOp j
      ((Jperp : ℂ) • ∑ k : Fin 3, ((anisoWeight Δ k : ℝ) : ℂ) • (spinHalf k ⊗ₖ spinHalf k))

/-- The physical two-leg spin-1/2 XXZ ladder is Hermitian. -/
theorem physicalHamiltonian_isHermitian (Δ Jperp : ℝ) (L : ℕ) :
    (physicalHamiltonian Δ Jperp L).IsHermitian := by
  refine (isSelfAdjoint_sum _ fun j _ ↦ isSelfAdjoint_sum _ fun α _ ↦
    bondOp_isHermitian j _ ?_).add (isSelfAdjoint_sum _ fun j _ ↦ siteOp_isHermitian j ?_)
  · change (_ • (legS α ⊗ₖ legS α))ᴴ = _
    rw [conjTranspose_smul, conjTranspose_kronecker, (legS_isHermitian α).eq,
      Complex.star_def, Complex.conj_ofReal]
  · change (_ • _)ᴴ = _
    rw [conjTranspose_smul, conjTranspose_sum, Complex.star_def, Complex.conj_ofReal]
    congr 1
    refine Finset.sum_congr rfl fun k _ ↦ ?_
    rw [conjTranspose_smul, conjTranspose_kronecker, (spinHalf_isHermitian k).eq,
      Complex.star_def, Complex.conj_ofReal]

/-- The spectrum of the physical two-leg spin-1/2 XXZ ladder with multiplicity. -/
noncomputable def physicalSpectrum (Δ Jperp : ℝ) (L : ℕ) : (Fin L → Fin 2 × Fin 2) → ℝ :=
  (physicalHamiltonian_isHermitian Δ Jperp L).eigenvalues

/-- The complex bond factors of `model Δ Jperp` are `(anisoFactor Δ α.2) • (c α.2 • legS α)`. -/
theorem Cc_eq (Δ Jperp : ℝ) (α : Fin 2 × Fin 3) :
    (model Δ Jperp).Cc α = ((anisoFactor Δ α.2 : ℝ) : ℂ) • (c α.2 • legS α) := by
  have h : (model Δ Jperp).Cc α =
      ((anisoFactor Δ α.2 : ℝ) : ℂ) • (if α.1 = 0 then Pc α.2 ⊗ₖ 1 else 1 ⊗ₖ Pc α.2) := by
    unfold RPRing.Cc
    simp only [model]
    split_ifs <;> ext ⟨a, b⟩ ⟨c', e⟩ <;> by_cases hbe : b = e <;> by_cases hac : a = c' <;>
      simp [Pc, kroneckerMap_apply, Matrix.one_apply, hbe, hac]
  rw [h, legS]
  split_ifs <;> rw [Pc_eq] <;> simp [smul_kronecker, kronecker_smul]

/-- The complex on-site term of `model Δ Jperp`. -/
theorem oc_eq (Δ Jperp : ℝ) :
    (model Δ Jperp).oc =
      ((-Jperp : ℝ) : ℂ) • ∑ k : Fin 3, ((anisoWeight Δ k : ℝ) : ℂ) • (Pc k ⊗ₖ Pc k) := by
  ext ⟨a, b⟩ ⟨c', e⟩
  simp [RPRing.oc, model, rungExchange, Pc, kroneckerMap_apply, Matrix.sum_apply, Finset.mul_sum]

/-- **Checkerboard sublattice rotation.** For `Δ ≥ 0` and any even ring length `L`, the physical
two-leg spin-1/2 XXZ ladder equals `model Δ Jperp` conjugated by `HeisenbergLadder.rungRot L`. -/
theorem physicalHamiltonian_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (Jperp : ℝ) {L : ℕ} (hL : Even L) :
    physicalHamiltonian Δ Jperp L =
      piTensor (rungRot L) * (model Δ Jperp).hamiltonian L *
        piTensor (fun i ↦ (rungRot L i)ᴴ) := by
  rw [(model Δ Jperp).conj_hamiltonian _ (rungRot_mul_conjTranspose L)
    (by rintro rfl; exact Nat.not_even_one hL), physicalHamiltonian]
  congr 1
  · refine Finset.sum_congr rfl fun j _ ↦ Finset.sum_congr rfl fun α _ ↦ ?_
    have hconj : ∀ k : Fin L,
        rungRot L k * (model Δ Jperp).Cc α * (rungRot L k)ᴴ =
          ((anisoFactor Δ α.2 : ℝ) : ℂ) • ((sign L k α * c α.2) • legS α) := by
      intro k
      rw [Cc_eq, Matrix.mul_smul, Matrix.smul_mul, conj_legS]
    rw [(model Δ Jperp).Dc_eq_of_refl rfl, hconj j, hconj (finRotate L j)]
    congr 1
    rw [smul_kronecker, kronecker_smul, smul_kronecker, kronecker_smul,
      smul_smul, smul_smul, smul_smul, ← neg_smul]
    congr 1
    have h1 : -(sign L j α * c α.2 * (sign L (finRotate L j) α * c α.2)) = 1 := by
      linear_combination (-(c α.2 ^ 2)) * sign_mul_sign hL j α + neg_s_mul_c_sq α.2
    have h2 := anisoFactor_mul_self_complex hΔ α.2
    calc ((anisoWeight Δ α.2 : ℝ) : ℂ)
        = ((anisoFactor Δ α.2 : ℝ) : ℂ) * ((anisoFactor Δ α.2 : ℝ) : ℂ) * 1 := by
          rw [h2, mul_one]
      _ = ((anisoFactor Δ α.2 : ℝ) : ℂ) * ((anisoFactor Δ α.2 : ℝ) : ℂ) *
            -(sign L j α * c α.2 * (sign L (finRotate L j) α * c α.2)) := by rw [h1]
      _ = -(((anisoFactor Δ α.2 : ℝ) : ℂ) * ((anisoFactor Δ α.2 : ℝ) : ℂ) *
            (sign L j α * c α.2) * (sign L (finRotate L j) α * c α.2)) := by ring
  · refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [oc_eq]
    congr 1
    rw [Matrix.mul_smul, Matrix.smul_mul, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum,
      Finset.smul_sum]
    refine Finset.sum_congr rfl fun k _ ↦ ?_
    rw [Matrix.mul_smul, Matrix.smul_mul]
    have hk : rungRot L j * (Pc k ⊗ₖ Pc k) * (rungRot L j)ᴴ = s k • (Pc k ⊗ₖ Pc k) := by
      unfold rungRot
      split_ifs <;> rw [kronecker_conj, rot_conj_Pc] <;>
        simp [smul_kronecker, kronecker_smul]
    rw [hk, Pc_eq]
    simp only [smul_kronecker, kronecker_smul, smul_smul]
    congr 1
    push_cast
    linear_combination (-(Jperp : ℂ) * (anisoWeight Δ k : ℂ)) * neg_s_mul_c_sq k

/-- On an even ring, the physical and rotated two-leg spin-1/2 XXZ ladders have the same spectrum
for every `Δ ≥ 0`. -/
theorem physicalSpectrum_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (Jperp : ℝ) {L : ℕ} (hL : Even L) :
    physicalSpectrum Δ Jperp L = (model Δ Jperp).spectrum L :=
  (model Δ Jperp).eigenvalues_eq_spectrum _ (rungRot_mul_conjTranspose L) _
    (physicalHamiltonian_eq hΔ Jperp hL)

end Leaderboard.Models.XXZLadder
