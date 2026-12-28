/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGaps.Spectral.OperatorBounds
import CertifiedGaps.PurityCriterion

/-!
# A certified gap turns an energy variance into a ground-state certificate

Let `H` be Hermitian with a nondegenerate lowest eigenvalue `E₀` and every other eigenvalue at
least `E₀ + Δ`. Let `ψ` be a unit vector with energy `E = ⟨ψ, H ψ⟩` and second moment
`S = ‖H ψ‖²`, so that the energy variance is `σ² = S - E²`. Write `x = E - E₀` and let `p` be the
weight of `ψ` outside the ground state. Then

* `Δ p ≤ x` (`gap_mul_weight_le`),
* `x (Δ - x) ≤ σ²` (`defect_mul_le_variance`),

and if an a priori lower bound `ℓ ≤ E₀` with `E - ℓ ≤ t < Δ` selects the lower branch of the
quadratic inequality,

* `E - σ² / (Δ - t) ≤ E₀ ≤ E` (`energy_enclosure`),
* `p ≤ σ² / (Δ (Δ - t))` (`weight_le`).

`ψ` is the output of any variational algorithm (a DMRG run); `Δ` is a certified gap. The
statements are first proved for a probability weight on a finite spectrum, then transferred to a
Hermitian matrix through its eigenbasis.
-/

open Matrix Finset

namespace CertifiedGroundStates

/-! ### Weights on a finite spectrum -/

section Weights

variable {κ : Type*} [Fintype κ] [DecidableEq κ] {w e : κ → ℝ} {m₀ : κ} {Δ : ℝ}

/-- The excess energy is the weighted sum of the excitation energies. -/
theorem sum_mul_sub (hw1 : ∑ m, w m = 1) :
    ∑ m, w m * (e m - e m₀) = ∑ m, w m * e m - e m₀ := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hw1, one_mul]

/-- The lowest level is a lower bound on the energy. -/
theorem ground_le_energy (hw : ∀ m, 0 ≤ w m) (hw1 : ∑ m, w m = 1) (hΔ : 0 ≤ Δ)
    (hgap : ∀ m, m ≠ m₀ → e m₀ + Δ ≤ e m) : e m₀ ≤ ∑ m, w m * e m := by
  have h : 0 ≤ ∑ m, w m * (e m - e m₀) := sum_nonneg fun m _ ↦ by
    by_cases hm : m = m₀
    · subst hm; simp
    · exact mul_nonneg (hw m) (by linarith [hgap m hm])
  rw [sum_mul_sub hw1] at h
  linarith

/-- **Weight bound.** The gap times the weight outside the lowest level is at most the excess
energy. -/
theorem gap_mul_weight_le (hw : ∀ m, 0 ≤ w m) (hw1 : ∑ m, w m = 1)
    (hgap : ∀ m, m ≠ m₀ → e m₀ + Δ ≤ e m) :
    Δ * (1 - w m₀) ≤ ∑ m, w m * e m - e m₀ := by
  have h : ∑ m, w m * (if m = m₀ then 0 else Δ) ≤ ∑ m, w m * (e m - e m₀) :=
    sum_le_sum fun m _ ↦ mul_le_mul_of_nonneg_left (by
      by_cases hm : m = m₀
      · subst hm; simp
      · simp only [hm, ite_false]; linarith [hgap m hm]) (hw m)
  have hl : ∑ m, w m * (if m = m₀ then 0 else Δ) = Δ * (1 - w m₀) := by
    have : ∀ m, w m * (if m = m₀ then 0 else Δ) = Δ * w m - Δ * (if m = m₀ then w m else 0) := by
      intro m; split_ifs <;> ring
    simp only [this, sum_sub_distrib, ← mul_sum, hw1, sum_ite_eq', mem_univ, ite_true]
    ring
  rw [hl, sum_mul_sub hw1] at h
  exact h

/-- **Quadratic inequality.** With `x = E - E₀` and variance `σ² = S - E²`, a gap `Δ` forces
`x (Δ - x) ≤ σ²`. -/
theorem defect_mul_le_variance (hw : ∀ m, 0 ≤ w m) (hw1 : ∑ m, w m = 1)
    (hgap : ∀ m, m ≠ m₀ → e m₀ + Δ ≤ e m) (hΔ : 0 ≤ Δ) :
    (∑ m, w m * e m - e m₀) * (Δ - (∑ m, w m * e m - e m₀)) ≤
      ∑ m, w m * e m ^ 2 - (∑ m, w m * e m) ^ 2 := by
  have h : 0 ≤ ∑ m, w m * ((e m - e m₀) * (e m - e m₀ - Δ)) := sum_nonneg fun m _ ↦ by
    by_cases hm : m = m₀
    · subst hm; simp
    · exact mul_nonneg (hw m) (mul_nonneg (by linarith [hgap m hm]) (by linarith [hgap m hm]))
  have hexp : ∑ m, w m * ((e m - e m₀) * (e m - e m₀ - Δ)) =
      ∑ m, w m * e m ^ 2 - (2 * e m₀ + Δ) * ∑ m, w m * e m + e m₀ * (e m₀ + Δ) := by
    have : ∀ m, w m * ((e m - e m₀) * (e m - e m₀ - Δ)) =
        w m * e m ^ 2 - (2 * e m₀ + Δ) * (w m * e m) + e m₀ * (e m₀ + Δ) * w m := by
      intro m; ring
    simp only [this, sum_add_distrib, sum_sub_distrib, ← mul_sum, hw1, mul_one]
  rw [hexp] at h
  nlinarith

/-- **Energy enclosure.** If an a priori lower bound `ℓ ≤ E₀` places the energy within `t < Δ`
of `ℓ`, then `E - σ² / (Δ - t) ≤ E₀`. -/
theorem sub_variance_div_le_ground (hw : ∀ m, 0 ≤ w m) (hw1 : ∑ m, w m = 1)
    (hgap : ∀ m, m ≠ m₀ → e m₀ + Δ ≤ e m) (hΔ : 0 ≤ Δ) {ℓ t : ℝ} (hℓ : ℓ ≤ e m₀)
    (ht : ∑ m, w m * e m - ℓ ≤ t) (htΔ : t < Δ) :
    ∑ m, w m * e m - (∑ m, w m * e m ^ 2 - (∑ m, w m * e m) ^ 2) / (Δ - t) ≤ e m₀ := by
  have hpos : 0 < Δ - t := by linarith
  have hx0 := ground_le_energy hw hw1 hΔ hgap
  have hq := defect_mul_le_variance hw hw1 hgap hΔ
  rw [sub_le_comm, le_div_iff₀ hpos]
  nlinarith

/-- **Fidelity bound.** Under the same hypotheses the weight outside the lowest level is at most
`σ² / (Δ (Δ - t))`. -/
theorem weight_le_variance_div (hw : ∀ m, 0 ≤ w m) (hw1 : ∑ m, w m = 1)
    (hgap : ∀ m, m ≠ m₀ → e m₀ + Δ ≤ e m) {ℓ t : ℝ} (hℓ : ℓ ≤ e m₀)
    (ht : ∑ m, w m * e m - ℓ ≤ t) (htΔ : t < Δ) (hΔ : 0 < Δ) :
    1 - w m₀ ≤ (∑ m, w m * e m ^ 2 - (∑ m, w m * e m) ^ 2) / (Δ * (Δ - t)) := by
  have hpos : 0 < Δ - t := by linarith
  have h1 := gap_mul_weight_le hw hw1 hgap
  have h2 := sub_variance_div_le_ground hw hw1 hgap hΔ.le hℓ ht htΔ
  rw [le_div_iff₀ (mul_pos hΔ hpos)]
  rw [sub_le_comm, le_div_iff₀ hpos] at h2
  nlinarith

end Weights

/-! ### Hermitian matrices -/

section Matrix

open CertifiedGaps CertifiedGaps.Spectral

variable {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ} (hH : H.IsHermitian)

/-- The weight of `ψ` on the `m`-th eigenvector of `H`. -/
noncomputable def eigWeight (ψ : n → ℂ) (m : n) : ℝ := ‖((eigU hH)ᴴ *ᵥ ψ) m‖ ^ 2

theorem eigWeight_nonneg (ψ : n → ℂ) (m : n) : 0 ≤ eigWeight hH ψ m := sq_nonneg _

theorem sum_eigWeight (ψ : n → ℂ) : ∑ m, eigWeight hH ψ m = nsq ψ := by
  conv_rhs => rw [← eigU_mulVec_star hH ψ, nsq_eigU, nsq_eq_sum]
  rfl

theorem sum_eigWeight_mul (ψ : n → ℂ) :
    ∑ m, eigWeight hH ψ m * hH.eigenvalues m = qform H ψ := by
  conv_rhs => rw [← eigU_mulVec_star hH ψ, qform_eigU]
  exact sum_congr rfl fun m _ ↦ mul_comm _ _

theorem sum_eigWeight_mul_sq (ψ : n → ℂ) :
    ∑ m, eigWeight hH ψ m * hH.eigenvalues m ^ 2 = nsq (H *ᵥ ψ) := by
  have hAU : H * eigU hH = eigU hH * ((eigU hH)ᴴ * H * eigU hH) := by
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, eigU_mul_star, Matrix.one_mul]
  rw [eigU_conj hH] at hAU
  conv_rhs => rw [← eigU_mulVec_star hH ψ, mulVec_mulVec, hAU, ← mulVec_mulVec, nsq_eigU,
    nsq_eq_sum]
  refine sum_congr rfl fun m _ ↦ ?_
  rw [mulVec_diagonal, norm_mul, mul_pow, eigWeight, RCLike.norm_ofReal, sq_abs]
  ring

variable {ψ : n → ℂ} {Δ ℓ t : ℝ} {m₀ : n}

/-- **Certificate, energy.** `H` Hermitian with lowest eigenvalue `E₀ = λ_{m₀}` and all others at
least `E₀ + Δ`; `ψ` a unit vector with `E = ⟨ψ, Hψ⟩`, `σ² = ‖Hψ‖² - E²`; `ℓ ≤ E₀` and
`E - ℓ ≤ t < Δ`. Then `E - σ²/(Δ - t) ≤ E₀ ≤ E`. -/
theorem energy_enclosure (hψ : nsq ψ = 1)
    (hgap : ∀ m, m ≠ m₀ → hH.eigenvalues m₀ + Δ ≤ hH.eigenvalues m) (hΔ : 0 ≤ Δ)
    (hℓ : ℓ ≤ hH.eigenvalues m₀) (ht : qform H ψ - ℓ ≤ t) (htΔ : t < Δ) :
    qform H ψ - (nsq (H *ᵥ ψ) - qform H ψ ^ 2) / (Δ - t) ≤ hH.eigenvalues m₀ ∧
      hH.eigenvalues m₀ ≤ qform H ψ := by
  have hw1 : ∑ m, eigWeight hH ψ m = 1 := (sum_eigWeight hH ψ).trans hψ
  rw [← sum_eigWeight_mul hH ψ, ← sum_eigWeight_mul_sq hH ψ] at *
  exact ⟨sub_variance_div_le_ground (eigWeight_nonneg hH ψ) hw1 hgap hΔ hℓ ht htΔ,
    ground_le_energy (eigWeight_nonneg hH ψ) hw1 hΔ hgap⟩

/-- **Certificate, fidelity.** Under the hypotheses of `energy_enclosure` with `Δ > 0`, the weight
of `ψ` outside the ground state is at most `σ² / (Δ (Δ - t))`. -/
theorem weight_le (hψ : nsq ψ = 1)
    (hgap : ∀ m, m ≠ m₀ → hH.eigenvalues m₀ + Δ ≤ hH.eigenvalues m) (hΔ : 0 < Δ)
    (hℓ : ℓ ≤ hH.eigenvalues m₀) (ht : qform H ψ - ℓ ≤ t) (htΔ : t < Δ) :
    1 - eigWeight hH ψ m₀ ≤ (nsq (H *ᵥ ψ) - qform H ψ ^ 2) / (Δ * (Δ - t)) := by
  have hw1 : ∑ m, eigWeight hH ψ m = 1 := (sum_eigWeight hH ψ).trans hψ
  rw [← sum_eigWeight_mul hH ψ, ← sum_eigWeight_mul_sq hH ψ] at *
  exact weight_le_variance_div (eigWeight_nonneg hH ψ) hw1 hgap hℓ ht htΔ hΔ

/-- The gap predicate `GapGT` of the two-purity criterion supplies the hypotheses: there is a
ground level `m₀` for which both conclusions hold. -/
theorem exists_certificate_of_gapGT (hψ : nsq ψ = 1) (hΔ : 0 < Δ)
    (hgap : GapGT hH.eigenvalues Δ) (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m)
    (ht : qform H ψ - ℓ ≤ t) (htΔ : t < Δ) :
    ∃ m₀, (∀ m, hH.eigenvalues m₀ ≤ hH.eigenvalues m) ∧
      qform H ψ - (nsq (H *ᵥ ψ) - qform H ψ ^ 2) / (Δ - t) ≤ hH.eigenvalues m₀ ∧
      hH.eigenvalues m₀ ≤ qform H ψ ∧
      1 - eigWeight hH ψ m₀ ≤ (nsq (H *ᵥ ψ) - qform H ψ ^ 2) / (Δ * (Δ - t)) := by
  obtain ⟨m₀, hm₀⟩ := hgap
  have hgap' : ∀ m, m ≠ m₀ → hH.eigenvalues m₀ + Δ ≤ hH.eigenvalues m := fun m hm ↦ (hm₀ m hm).le
  refine ⟨m₀, fun m ↦ ?_, (energy_enclosure hH hψ hgap' hΔ.le (hℓ m₀) ht htΔ).1,
    (energy_enclosure hH hψ hgap' hΔ.le (hℓ m₀) ht htΔ).2,
    weight_le hH hψ hgap' hΔ (hℓ m₀) ht htΔ⟩
  by_cases hm : m = m₀
  · rw [hm]
  · linarith [hm₀ m hm]

end Matrix

end CertifiedGroundStates
