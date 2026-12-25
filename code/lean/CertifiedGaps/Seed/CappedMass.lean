/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.FractionalCappedMass

/-!
# Power sums of bounded weights

Bounds on `∑ⱼ tⱼⁿ` for nonnegative weights `tⱼ` from their total mass and a cap on each weight.
In a seed, the weights are `λ^q` for the transfer eigenvalues `λ` of one symmetry sector: the
filters cap each `|λ|`, the table bounds the mass `∑ λ^q`, and the bounds below control the
higher moments `∑ λ^(q r)` (eq. (c-capped) of the certificate note).

## Main results

* `sum_pow_succ_le`: the chord bound `∑ tⱼ^(r+1) ≤ cʳ ∑ tⱼ` for weights in `[0, c]`.
* `sum_pow_le_pow_sum`: superadditivity `∑ tⱼⁿ ≤ (∑ tⱼ)ⁿ`.
* `pow_add_add_pow_le`: moving mass from the smaller to the larger of two weights raises the sum
  of `n`th powers.
* `sum_pow_le_capped`: the capped-mass bound with one full bar, `∑ tⱼⁿ ≤ hⁿ + (m - h)ⁿ` for
  weights in `[0, h]` of mass at most `m ∈ [h, 2h]`.
-/

@[expose] public section

open Finset

namespace CertifiedGaps

section PowerSums

variable {κ : Type*} (s : Finset κ) (t : κ → ℝ)

/-- The chord bound: weights in `[0, c]` have `∑ tⱼ^(r+1) ≤ cʳ ∑ tⱼ`. -/
theorem sum_pow_succ_le (ht0 : ∀ j ∈ s, 0 ≤ t j) {c : ℝ} (htc : ∀ j ∈ s, t j ≤ c) (r : ℕ) :
    ∑ j ∈ s, t j ^ (r + 1) ≤ c ^ r * ∑ j ∈ s, t j := by
  have hp : 1 ≤ ((r + 1 : ℕ) : ℝ) := by simp
  have hr : ((r + 1 : ℕ) : ℝ) - 1 = r := by simp
  simpa only [hr, Real.rpow_natCast] using sum_rpow_le_chord s t ht0 htc hp

/-- Superadditivity of `tⁿ`: nonnegative weights have `∑ tⱼⁿ ≤ (∑ tⱼ)ⁿ` for `n ≥ 1`. -/
theorem sum_pow_le_pow_sum (ht0 : ∀ j ∈ s, 0 ≤ t j) {n : ℕ} (hn : 1 ≤ n) :
    ∑ j ∈ s, t j ^ n ≤ (∑ j ∈ s, t j) ^ n := by
  have hp : 1 ≤ (n : ℝ) := by exact_mod_cast hn
  simpa only [Real.rpow_natCast] using sum_rpow_le_of_sum_le s t ht0 le_rfl hp

end PowerSums

/-- Increments of `xⁿ` grow with `x`: `(y + d)ⁿ - yⁿ ≤ (x + d)ⁿ - xⁿ` for `0 ≤ y ≤ x`, `d ≥ 0`.
Equivalently, moving mass `d` from the smaller to the larger of two weights raises the sum of
`n`th powers. -/
theorem pow_add_add_pow_le {x y d : ℝ} (hy : 0 ≤ y) (hyx : y ≤ x) (hd : 0 ≤ d) (n : ℕ) :
    x ^ n + (y + d) ^ n ≤ (x + d) ^ n + y ^ n := by
  have eq : x + d + y - x = y + d := by rw [add_assoc, add_sub_cancel_left, add_comm]
  exact if hn : n = 0 then by simp [hn] else
    have hp : 1 ≤ (n : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hn
    by simpa only [eq, Real.rpow_natCast] using
      rpow_pair_le hy hyx (le_add_of_nonneg_right hd) hp

/-- **Capped masses** (eq. (c-capped) with one full bar). Weights `tⱼ ∈ [0, h]` of total mass at
most `m`, with `h ≤ m ≤ 2h`, have `∑ tⱼⁿ ≤ hⁿ + (m - h)ⁿ` for `n ≥ 1`. -/
theorem sum_pow_le_capped {κ : Type*} (s : Finset κ) (t : κ → ℝ) {h m : ℝ}
    (ht0 : ∀ j ∈ s, 0 ≤ t j) (hth : ∀ j ∈ s, t j ≤ h) (hsum : ∑ j ∈ s, t j ≤ m)
    (hhm : h ≤ m) (hm2 : m ≤ 2 * h) {n : ℕ} (hn : 1 ≤ n) :
    ∑ j ∈ s, t j ^ n ≤ h ^ n + (m - h) ^ n := by
  have hp : 1 ≤ (n : ℝ) := by exact_mod_cast hn
  simpa only [Real.rpow_natCast] using sum_rpow_le_capped s t ht0 hth hsum hhm hm2 hp

end CertifiedGaps
