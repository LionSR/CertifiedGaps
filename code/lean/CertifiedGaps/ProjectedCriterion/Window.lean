/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.Scales

/-! Passing from bounds on the projected trace to individual excitations. -/

@[expose] public section

namespace CertifiedGaps.ProjectedCriterion

open Real

/-- Secant inequality for d ↦ u^d. -/
theorem chord {u d b : ℝ} (hu : 0 < u) (hd : 0 < d) (h : d ≤ b) :
    u ^ d - 1 ≤ d / b * (u ^ b - 1) :=
  have hb := hd.trans_le h
  have hc := convexOn_exp.2 (Set.mem_univ (log u * b)) (Set.mem_univ 0)
    (div_nonneg hd.le hb.le) (sub_nonneg.mpr ((div_le_one hb).mpr h))
    (show d / b + (1 - d / b) = 1 by ring)
  have he : d / b * (log u * b) + (1 - d / b) * 0 = log u * d := by field_simp; ring
  have hh : exp (log u * d) ≤ d / b * exp (log u * b) + (1 - d / b) := by
    simpa only [smul_eq_mul, he, exp_zero, mul_one] using hc
  by rw [rpow_def_of_pos hu, rpow_def_of_pos hu]; linarith

/-- The factor d exp(A/d) decreases up to d = A. -/
theorem twistFactor {a d A : ℝ} (ha : 0 < a) (h : a ≤ d) (hd : d ≤ A) :
    d * exp (A / d) ≤ a * exp (A / a) :=
  have hpos := ha.trans_le h
  have hx : d ≤ a * ((A / a - A / d) + 1) := by
    field_simp
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hd)]
  calc
    _ ≤ a * exp (A / a - A / d) * exp (A / d) := mul_le_mul_of_nonneg_right
      (hx.trans (mul_le_mul_of_nonneg_left (add_one_le_exp _) ha.le)) (exp_pos _).le
    _ = _ := by rw [mul_assoc, ← exp_add, sub_add_cancel]

/-- One estimate handles both the short interval at 32 and every later scale. -/
theorem window {u a b d A t : ℝ} (hu : 1 ≤ u) (ha : 0 < a) (had : a ≤ d)
    (hdb : d ≤ b) (hA : d ≤ A)
    (test : a / b * (u ^ b - 1) * exp (A / a) < 6 * exp (-(t / 100))) :
    (u ^ d - 1) * exp (A / d) < 6 * exp (-(t / 100)) :=
  have hd := ha.trans_le had
  have hb := hd.trans_le hdb
  have hn := sub_nonneg.mpr (one_le_rpow hu hb.le)
  calc
    _ ≤ d / b * (u ^ b - 1) * exp (A / d) :=
      mul_le_mul_of_nonneg_right (chord (zero_lt_one.trans_le hu) hd hdb) (exp_pos _).le
    _ = (u ^ b - 1) / b * (d * exp (A / d)) := by ring
    _ ≤ (u ^ b - 1) / b * (a * exp (A / a)) :=
      mul_le_mul_of_nonneg_left (twistFactor ha had hA) (div_nonneg hn hb.le)
    _ = a / b * (u ^ b - 1) * exp (A / a) := by ring
    _ < _ := test

theorem shortWindow {d : ℝ} (hd : 2 ≤ d) (hu : d ≤ 2.75) :
    (1.36 ^ d - 1) * exp (3 / d) < 6 * exp (-(32 / 100)) :=
  have hp : (1.36 : ℝ) ^ (2.75 : ℝ) ≤ 2.33 :=
    powerUpper 11 4 (by norm_num) (by norm_num) (by decide) (by norm_num) (by norm_num)
  have he : exp (3 / 2 + 32 / 100) ≤ 6.18 :=
    expUpper 91 50 (by norm_num) (by decide) (by norm_num) (by norm_num)
  have h : 2 / 2.75 * ((1.36 : ℝ) ^ (2.75 : ℝ) - 1) * exp (3 / 2 + 32 / 100) < 6 :=
    (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (sub_le_sub hp le_rfl) (by norm_num : (0 : ℝ) ≤ 2 / 2.75))
      (exp_pos _).le).trans_lt (by linarith)
  window (by norm_num) (by norm_num) hd hu (by linarith)
    (by
      rw [exp_neg, ← div_eq_mul_inv, lt_div_iff₀ (exp_pos _), mul_assoc, ← exp_add]
      exact h)

theorem longWindow (j : ℕ) {d : ℝ} (hd : 2.75 ≤ d) (hu : d ≤ 5.5) :
    (U j ^ d - 1) * exp (6.75 / d) < 6 * exp (-(beta (N j) / 100)) :=
  have he : exp (6.75 / 2.75) ≤ 12 :=
    expUpper 27 11 (by norm_num) (by decide) (by norm_num) (by norm_num)
  have hs : U j ^ (5.5 : ℝ) - 1 < exp (-(beta (N j) / 100)) := entries j
  have he' := mul_le_mul_of_nonneg_left he (exp_pos (-(beta (N j) / 100))).le
  window (uLower j) (by norm_num) hd hu (by linarith)
    ((mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left hs (by norm_num : (0 : ℝ) < 2.75 / 5.5))
      (exp_pos _)).trans_le (by linarith))

end CertifiedGaps.ProjectedCriterion
