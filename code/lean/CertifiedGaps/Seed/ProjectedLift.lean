/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.Convex.SpecificFunctions.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Section III. Group all unspecified mass into a dummy group before applying
this lemma. The distinguished weight lies in [u,v] with v = min G R. -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedLift

open Real Finset

/-- Increase in the power sum from allocating mass r to d copies of weight w. -/
def gain (p d w r : ℝ) := d * ((w + r / d) ^ p - w ^ p)

variable {p d w R u x v B : ℝ}

/-- It suffices to check a single recipient at both endpoints. -/
theorem endpoints (hp : 1 ≤ p) (hd : 0 < d) (hw : 0 ≤ w)
    (hu : 0 ≤ u) (hl : u ≤ x) (hh : x ≤ v) (hv : v ≤ R)
    (left : u ^ p + gain p d w (R - u) ≤ B) (right : v ^ p + gain p d w (R - v) ≤ B) :
    x ^ p + gain p d w (R - x) ≤ B :=
  if e : u = v then (le_antisymm hh (e ▸ hl : v ≤ x)) ▸ right
  else
    have h := sub_pos.mpr (lt_of_le_of_ne (hl.trans hh) e)
    let a := (v - x) / (v - u)
    let b := (x - u) / (v - u)
    have ha : 0 ≤ a := div_nonneg (sub_nonneg.mpr hh) h.le
    have hb : 0 ≤ b := div_nonneg (sub_nonneg.mpr hl) h.le
    have hab : a + b = 1 := by unfold a b; field_simp; ring
    have hx : a * u + b * v = x := by unfold a b; field_simp; ring
    have hy : a * (w + (R - u) / d) + b * (w + (R - v) / d) = w + (R - x) / d := by
      unfold a b
      field_simp
      ring
    have h₁ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr hu)
      (Set.mem_Ici.mpr (hu.trans (hl.trans hh))) ha hb hab
    have hn (t : ℝ) (ht : t ≤ R) : 0 ≤ w + (R - t) / d :=
      add_nonneg hw (div_nonneg (sub_nonneg.mpr ht) hd.le)
    have h₂ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr (hn u ((hl.trans hh).trans hv)))
      (Set.mem_Ici.mpr (hn v hv)) ha hb hab
    have h₃ := add_le_add (mul_le_mul_of_nonneg_left left ha) (mul_le_mul_of_nonneg_left right hb)
    by
      simp only [smul_eq_mul, hx, hy] at h₁ h₂
      unfold gain at h₃ ⊢
      linarith only [h₁, mul_le_mul_of_nonneg_left h₂ hd.le, h₃,
        congrArg (fun z => z * (B + d * w ^ p)) hab]

theorem fractionalGain (hp : 1 ≤ p) (hd : 0 < d) (hw : 0 ≤ w)
    {r t : ℝ} (ht : 0 < t) (hr : 0 ≤ r) (hle : r ≤ t) :
    gain p d w r ≤ r / t * gain p d w t :=
  have h := (convexOn_rpow hp).2 (Set.mem_Ici.mpr (add_nonneg hw (div_nonneg ht.le hd.le)))
    (Set.mem_Ici.mpr hw) (div_nonneg hr ht.le) (sub_nonneg.mpr ((div_le_one ht).mpr hle))
    (show r / t + (1 - r / t) = 1 by ring)
  have he : r / t * (w + t / d) + (1 - r / t) * w = w + r / d := by field_simp; ring
  by
    simp only [smul_eq_mul, he] at h
    unfold gain
    linarith only [mul_le_mul_of_nonneg_left h hd.le]

/-- Convex concentration of a residual allocated among finitely many groups.
B is the desired bound after subtracting the baseline sum ∑ dᵢ wᵢᵖ. -/
theorem residual {ι : Type*} (s : Finset ι) (d w r : ι → ℝ)
    (hp : 1 ≤ p) (hd : ∀ i ∈ s, 0 < d i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hu : 0 ≤ u) (hl : u ≤ x) (hh : x ≤ v) (hv : v ≤ R)
    (mass : ∑ i ∈ s, r i = R - x)
    (left : ∀ i ∈ s, u ^ p + gain p (d i) (w i) (R - u) ≤ B)
    (right : ∀ i ∈ s, v ^ p + gain p (d i) (w i) (R - v) ≤ B)
    (nonempty : s.Nonempty) :
    x ^ p + ∑ i ∈ s, gain p (d i) (w i) (r i) ≤ B :=
  have h (i) (hi : i ∈ s) := endpoints hp (hd i hi) (hw i hi) hu hl hh hv (left i hi) (right i hi)
  have hle (i) (hi : i ∈ s) := (single_le_sum hr hi).trans_eq mass
  if e : x = R then
    have hz (i) (hi : i ∈ s) : r i = 0 := le_antisymm (by linarith [hle i hi]) (hr i hi)
    have hsum : ∑ i ∈ s, gain p (d i) (w i) (r i) = 0 :=
      sum_eq_zero fun i hi => by simp [hz i hi, gain]
    by rw [hsum]; simpa [e, gain] using h nonempty.choose nonempty.choose_spec
  else
    have ht := sub_pos.mpr (lt_of_le_of_ne (hh.trans hv) e)
    have h₁ (i) (hi : i ∈ s) : gain p (d i) (w i) (r i) ≤ r i / (R - x) * (B - x^p) :=
      (fractionalGain hp (hd i hi) (hw i hi) ht (hr i hi) (hle i hi)).trans
        (mul_le_mul_of_nonneg_left (le_sub_iff_add_le'.mpr (h i hi)) (div_nonneg (hr i hi) ht.le))
    have h₂ := sum_le_sum h₁
    by
      simp only [div_eq_mul_inv, ← sum_mul, mass, mul_inv_cancel₀ ht.ne', one_mul] at h₂
      exact le_sub_iff_add_le'.mp h₂

end CertifiedGaps.ProjectedLift
