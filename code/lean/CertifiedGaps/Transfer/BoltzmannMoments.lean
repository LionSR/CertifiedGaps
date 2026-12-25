/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.Lift

/-!
# Real moments of finite Boltzmann sums

The same sequence of weights represents every positive temperature multiplier. Padding
the finite spectrum with zeros gives the index type used for countable transfer spectra.
-/

@[expose] public section

open Real Function

namespace CertifiedGaps.BoltzmannRep

/-- At fixed inverse temperature `b`, raising each Boltzmann weight to `x` gives the trace at
`b * x`. Positivity of `x` ensures the added zeros contribute nothing. -/
theorem moments {f : ℝ → ℝ} (h : BoltzmannRep f) (b : ℝ) :
    ∃ w : ℕ → ℝ, (∀ k, 0 ≤ w k) ∧ ∀ x : ℝ, 0 < x → HasSum (fun k ↦ w k ^ x) (f (b * x)) :=
  let ⟨ι, _, E, hE⟩ := h
  let ⟨e, he⟩ := Countable.exists_injective_nat ι
  let v := fun i ↦ exp (-(b * E i))
  let w := extend e v (0 : ℕ → ℝ)
  have hv : 0 ≤ v := fun i ↦ (exp_pos _).le
  have hw : 0 ≤ w := extend_nonneg hv le_rfl
  ⟨w, hw, fun x hx ↦
    have pad (k) (hk : k ∉ Set.range e) : w k ^ x = 0 :=
      (congrArg (· ^ x) (extend_apply' v (0 : ℕ → ℝ) k hk)).trans (zero_rpow hx.ne')
    have sum : HasSum (fun i ↦ exp (-(b * x * E i))) (f (b * x)) :=
      (hE (b * x)).symm ▸ hasSum_fintype _
    (he.hasSum_iff (f := fun k ↦ w k ^ x) pad).mp <| sum.congr_fun fun i ↦ by
      rw [comp_apply, show w (e i) = v i from he.extend_apply v 0 i,
        show v i = exp (-(b * E i)) from rfl, ← exp_mul, neg_mul, mul_right_comm]⟩

end CertifiedGaps.BoltzmannRep
