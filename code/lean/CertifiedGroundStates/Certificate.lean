/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.GapVariance

/-!
# The variational certificate with enclosed inputs

`CertifiedGroundStates.exists_certificate_of_gapGT` for a state that is not normalized and whose
energy and
variance are known only through bounds, which is how a computer delivers them:

* `e_lo ‖ψ‖² ≤ ⟨ψ, H ψ⟩ ≤ e_hi ‖ψ‖²`,
* `‖H ψ‖² ‖ψ‖² - ⟨ψ, H ψ⟩² ≤ V ‖ψ‖⁴`,
* every eigenvalue is at least `ℓ`, and `e_hi - ℓ ≤ t < Δ`.

Conclusion (`certificate`): the ground energy `E₀` satisfies
`e_lo - V / (Δ - t) ≤ E₀ ≤ e_hi`, and the weight of `ψ` outside the ground state is at most
`V / (Δ (Δ - t)) ‖ψ‖²`.

The lower bound on `E₀` is a new `ℓ`. Used at the same length it sharpens the conclusion; used
at a longer ring through `RPRing.mul_le_spectrum` it selects the branch there, so certificates
propagate from scale to scale.
-/

open Matrix Finset

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

variable {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ} (hH : H.IsHermitian)
  {ψ : n → ℂ} {Δ ℓ t e_lo e_hi V : ℝ}

/-- **Variational certificate.** See the module docstring. -/
theorem certificate (hψ : 0 < nsq ψ) (hΔ : 0 < Δ) (hgap : GapGT hH.eigenvalues Δ)
    (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m)
    (hlo : e_lo * nsq ψ ≤ qform H ψ) (hhi : qform H ψ ≤ e_hi * nsq ψ)
    (hV : nsq (H *ᵥ ψ) * nsq ψ - qform H ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - ℓ ≤ t) (htΔ : t < Δ) :
    ∃ m₀, (∀ m, hH.eigenvalues m₀ ≤ hH.eigenvalues m) ∧
      e_lo - V / (Δ - t) ≤ hH.eigenvalues m₀ ∧ hH.eigenvalues m₀ ≤ e_hi ∧
      nsq ψ - eigWeight hH ψ m₀ ≤ V / (Δ * (Δ - t)) * nsq ψ := by
  obtain ⟨m₀, hm₀⟩ := hgap
  have hgap' : ∀ m, m ≠ m₀ → hH.eigenvalues m₀ + Δ ≤ hH.eigenvalues m := fun m hm ↦ (hm₀ m hm).le
  have hpos : 0 < Δ - t := by linarith
  set N := nsq ψ with hN
  -- Normalized weights on the spectrum.
  set w : n → ℝ := fun m ↦ eigWeight hH ψ m / N with hw
  have hw0 : ∀ m, 0 ≤ w m := fun m ↦ div_nonneg (eigWeight_nonneg hH ψ m) hψ.le
  have hw1 : ∑ m, w m = 1 := by
    rw [hw, ← sum_div, sum_eigWeight, div_self hψ.ne']
  have hE : ∑ m, w m * hH.eigenvalues m = qform H ψ / N := by
    rw [← sum_eigWeight_mul hH ψ, sum_div]
    exact sum_congr rfl fun m _ ↦ by rw [hw]; ring
  have hS : ∑ m, w m * hH.eigenvalues m ^ 2 = nsq (H *ᵥ ψ) / N := by
    rw [← sum_eigWeight_mul_sq hH ψ, sum_div]
    exact sum_congr rfl fun m _ ↦ by rw [hw]; ring
  have helo : e_lo ≤ qform H ψ / N := (le_div_iff₀ hψ).mpr hlo
  have hehi : qform H ψ / N ≤ e_hi := (div_le_iff₀ hψ).mpr hhi
  have hvar : nsq (H *ᵥ ψ) / N - (qform H ψ / N) ^ 2 ≤ V := by
    have : nsq (H *ᵥ ψ) / N - (qform H ψ / N) ^ 2 =
        (nsq (H *ᵥ ψ) * N - qform H ψ ^ 2) / N ^ 2 := by
      field_simp
    rw [this, div_le_iff₀ (pow_pos hψ 2)]
    exact hV
  have ht' : ∑ m, w m * hH.eigenvalues m - ℓ ≤ t := by rw [hE]; linarith
  have h1 := sub_variance_div_le_ground hw0 hw1 hgap' hΔ.le (hℓ m₀) ht' htΔ
  have h2 := ground_le_energy hw0 hw1 hΔ.le hgap'
  have h3 := weight_le_variance_div hw0 hw1 hgap' (hℓ m₀) ht' htΔ hΔ
  rw [hE, hS] at h1 h3
  rw [hE] at h2
  have hdiv : (nsq (H *ᵥ ψ) / N - (qform H ψ / N) ^ 2) / (Δ - t) ≤ V / (Δ - t) :=
    div_le_div_of_nonneg_right hvar hpos.le
  have hdiv2 : (nsq (H *ᵥ ψ) / N - (qform H ψ / N) ^ 2) / (Δ * (Δ - t)) ≤ V / (Δ * (Δ - t)) :=
    div_le_div_of_nonneg_right hvar (mul_pos hΔ hpos).le
  refine ⟨m₀, fun m ↦ ?_, by linarith, by linarith, ?_⟩
  · by_cases hm : m = m₀
    · rw [hm]
    · linarith [hm₀ m hm]
  · have h4 : 1 - w m₀ ≤ V / (Δ * (Δ - t)) := h3.trans hdiv2
    have h5 := mul_le_mul_of_nonneg_right h4 hψ.le
    have h6 : (1 - w m₀) * N = N - eigWeight hH ψ m₀ := by
      rw [hw]; field_simp
    linarith

end CertifiedGroundStates
