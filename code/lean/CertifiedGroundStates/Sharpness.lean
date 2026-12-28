/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib.Tactic

/-!
# Energy, variance and gap alone do not determine the ground energy

The certificate of `CertifiedGroundStates.certificate` uses four numbers: the energy `E` and the
variance
`σ²` of a state, a gap `Δ`, and an a priori lower bound on the ground energy that selects the
lower root of `x (Δ - x) ≤ σ²`, `x = E - E₀`. The last input cannot be dropped.

`two_branches`: for every `0 < x < Δ` there are two two-level systems, given by levels
`e, e' : Fin 2 → ℝ` with the same gap `Δ` and spectral weights `w, w'` of a state, with the same
energy `x` and the same variance `x (Δ - x)`, but with ground energies `0` and `2 x - Δ` and
ground-state weights `1 - x / Δ` and `x / Δ`. So from `(E, σ², Δ)` alone the ground energy is
undetermined by `Δ - 2 x` and the fidelity can be either of the two roots. The same example
shows that the bounds of the certificate are attained (`x (Δ - x) = σ²` exactly).
-/

namespace CertifiedGroundStates

/-- **Two branches.** Two two-level systems with the same gap, and states in them with the same
energy and variance, whose ground energies differ by `Δ - 2 x` and whose ground-state weights
are `1 - x / Δ` and `x / Δ`. -/
theorem two_branches {Δ x : ℝ} (hx : 0 < x) (hxΔ : x < Δ) :
    ∃ e e' w w' : Fin 2 → ℝ,
      (e 1 - e 0 = Δ ∧ e' 1 - e' 0 = Δ) ∧
      (∀ i, 0 ≤ w i) ∧ (∀ i, 0 ≤ w' i) ∧ w 0 + w 1 = 1 ∧ w' 0 + w' 1 = 1 ∧
      (w 0 * e 0 + w 1 * e 1 = x ∧ w' 0 * e' 0 + w' 1 * e' 1 = x) ∧
      (w 0 * e 0 ^ 2 + w 1 * e 1 ^ 2 - x ^ 2 = x * (Δ - x) ∧
        w' 0 * e' 0 ^ 2 + w' 1 * e' 1 ^ 2 - x ^ 2 = x * (Δ - x)) ∧
      e 0 = 0 ∧ e' 0 = 2 * x - Δ ∧ w 0 = 1 - x / Δ ∧ w' 0 = x / Δ := by
  have hΔ : 0 < Δ := hx.trans hxΔ
  have h1 : 0 ≤ x / Δ := (div_pos hx hΔ).le
  have h2 : x / Δ ≤ 1 := (div_le_one hΔ).2 hxΔ.le
  refine ⟨![0, Δ], ![2 * x - Δ, 2 * x], ![1 - x / Δ, x / Δ], ![x / Δ, 1 - x / Δ],
    ⟨by simp, by simp⟩, ?_, ?_, by simp, by simp, ⟨?_, ?_⟩, ⟨?_, ?_⟩, by simp, by simp, by simp,
    by simp⟩
  · intro i; fin_cases i <;> simp <;> linarith
  · intro i; fin_cases i <;> simp <;> linarith
  · simp; field_simp
  · simp; field_simp; ring
  · simp; field_simp
  · simp; field_simp; ring

end CertifiedGroundStates
