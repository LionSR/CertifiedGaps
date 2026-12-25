/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.Convex.SpecificFunctions.Basic

/-!
# Capped mass for real powers

A nonnegative list of total mass at most `m` and individual weights at most `h`, where
`h ≤ m ≤ 2h`, has `p`th moment at most `h ^ p + (m - h) ^ p` for every real `p ≥ 1`.
Fractional powers arise when the ratio of successive ring lengths is nonintegral.
-/

@[expose] public section

open Finset Real

namespace CertifiedGaps

variable {κ : Type*} (s : Finset κ) (t : κ → ℝ) {p : ℝ}

private theorem rpow_pred_mul {b : ℝ} (hb : 0 ≤ b) (hp : 1 ≤ p) :
    b ^ (p - 1) * b = b ^ p :=
  have h : p - 1 + 1 ≠ 0 := (sub_add_cancel p 1).trans_ne (zero_lt_one.trans_le hp).ne'
  (rpow_add_one' hb h).symm.trans (congrArg (b ^ ·) (sub_add_cancel p 1))

/-- The chord from zero to the cap bounds every term of a real power sum. -/
theorem sum_rpow_le_chord (ht0 : ∀ i ∈ s, 0 ≤ t i) {c : ℝ} (htc : ∀ i ∈ s, t i ≤ c)
    (hp : 1 ≤ p) : ∑ i ∈ s, t i ^ p ≤ c ^ (p - 1) * ∑ i ∈ s, t i :=
  (sum_le_sum fun i hi ↦ (rpow_pred_mul (ht0 i hi) hp).symm.trans_le
    (mul_le_mul_of_nonneg_right
      (rpow_le_rpow (ht0 i hi) (htc i hi) (sub_nonneg.mpr hp)) (ht0 i hi))).trans_eq
    (mul_sum _ _ _).symm

/-- Without an individual cap the whole mass may be concentrated in one weight. -/
theorem sum_rpow_le_of_sum_le (ht0 : ∀ i ∈ s, 0 ≤ t i) {m : ℝ} (hs : ∑ i ∈ s, t i ≤ m)
    (hp : 1 ≤ p) : ∑ i ∈ s, t i ^ p ≤ m ^ p :=
  have hm := (sum_nonneg ht0).trans hs
  have bound := sum_rpow_le_chord s t ht0 (fun _ hi ↦ (single_le_sum ht0 hi).trans hs) hp
  bound.trans ((mul_le_mul_of_nonneg_left hs (rpow_nonneg hm _)).trans_eq (rpow_pred_mul hm hp))

/-- For fixed total mass, moving two weights apart increases their power sum. -/
theorem rpow_pair_le {d x c : ℝ} (hd : 0 ≤ d) (hl : d ≤ x) (hu : x ≤ c) (hp : 1 ≤ p) :
    x ^ p + (c + d - x) ^ p ≤ c ^ p + d ^ p :=
  have hseg : x ∈ segment ℝ d c := (segment_eq_Icc (hl.trans hu)).symm ▸
    (show x ∈ Set.Icc d c from ⟨hl, hu⟩)
  let ⟨a, b, ha, hb, hab, hx⟩ := hseg
  have hc := hd.trans (hl.trans hu)
  have h₁ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr hd) (Set.mem_Ici.mpr hc) ha hb hab
  have h₂ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr hc) (Set.mem_Ici.mpr hd) ha hb hab
  have combine (u v : ℝ) : a • u + b • v + (a • v + b • u) = u + v := by
    rw [add_add_add_comm, ← smul_add, ← smul_add, add_comm v u, ← add_smul, hab, one_smul]
  have hy : a • c + b • d = c + d - x := eq_sub_iff_add_eq.mpr
    ((congrArg (a • c + b • d + ·) hx.symm).trans (combine c d))
  by simpa only [hx, hy] using
    (add_le_add h₁ h₂).trans_eq ((combine (d ^ p) (c ^ p)).trans (add_comm _ _))

/-- The two comparison weights `c ≥ d ≥ 0` may be specified directly, avoiding a subtraction
when the cap and the residual are given separately. -/
theorem sum_rpow_le_pair {c d : ℝ} (ht0 : ∀ i ∈ s, 0 ≤ t i) (htc : ∀ i ∈ s, t i ≤ c)
    (hs : ∑ i ∈ s, t i ≤ c + d) (hd : 0 ≤ d) (hdc : d ≤ c) (hp : 1 ≤ p) :
    ∑ i ∈ s, t i ^ p ≤ c ^ p + d ^ p :=
  if h : ∀ i ∈ s, t i ≤ d then
    -- All terms lie under the smaller cap, so its chord suffices.
    calc
      _ ≤ d ^ (p - 1) * (c + d) := (sum_rpow_le_chord s t ht0 h hp).trans
        (mul_le_mul_of_nonneg_left hs (rpow_nonneg hd _))
      _ ≤ c ^ (p - 1) * c + d ^ (p - 1) * d := (mul_add _ _ _).trans_le
        (add_le_add (mul_le_mul_of_nonneg_right
          (rpow_le_rpow hd hdc (sub_nonneg.mpr hp)) (hd.trans hdc)) le_rfl)
      _ = _ := congrArg₂ (· + ·) (rpow_pred_mul (hd.trans hdc) hp) (rpow_pred_mul hd hp)
  else
    -- Isolate a term between the two caps, then collapse the remaining mass.
    letI := Classical.decEq κ
    have hex : ∃ i ∈ s, d < t i := by simpa only [not_forall, not_le, exists_prop] using h
    let ⟨i, hi, hi'⟩ := hex
    have hr : ∑ k ∈ s.erase i, t k ≤ c + d - t i :=
      le_sub_iff_add_le.mpr ((sum_erase_add _ t hi).trans_le hs)
    have hrest := sum_rpow_le_of_sum_le (s.erase i) t
      (fun k hk ↦ ht0 k (mem_of_mem_erase hk)) hr hp
    (add_sum_erase _ (fun k ↦ t k ^ p) hi).symm.trans_le
      ((add_le_add le_rfl hrest).trans (rpow_pair_le hd hi'.le (htc i hi) hp))

/-- A real power sum is maximized by filling the cap `h` and placing all remaining mass
in one other entry, provided that the mass budget lies between `h` and `2h`. -/
theorem sum_rpow_le_capped {h m : ℝ} (ht0 : ∀ j ∈ s, 0 ≤ t j) (hth : ∀ j ∈ s, t j ≤ h)
    (hsum : ∑ j ∈ s, t j ≤ m) (hhm : h ≤ m) (hm2 : m ≤ 2 * h) (hp : 1 ≤ p) :
    ∑ j ∈ s, t j ^ p ≤ h ^ p + (m - h) ^ p :=
  sum_rpow_le_pair s t ht0 hth (hsum.trans_eq (add_sub_cancel h m).symm)
    (sub_nonneg.mpr hhm) (sub_le_iff_le_add.mpr (hm2.trans_eq (two_mul h))) hp

end CertifiedGaps
