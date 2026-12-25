/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.Bounds

/-! The comparison after the seven finite rows. -/

@[expose] public section

namespace CertifiedGaps.ProjectedCriterion

open Real

/-- Factoring out x leaves a polynomial with positive coefficients. -/
theorem fourth {x : ℝ} (hx : 0 ≤ x) (h : x ≤ 1 / 40) :
    (1 + x / 10) ^ 4 ≤ 1 + 0.402 * x :=
  calc
    _ = 1 + (0.4 + 0.06 * x + 0.004 * x ^ 2 + 0.0001 * x ^ 3) * x := by ring
    _ ≤ 1 + (0.4 + 0.06 * (1 / 40) + 0.004 * (1 / 40) ^ 2 +
        0.0001 * (1 / 40) ^ 3) * x := by gcongr
    _ ≤ _ := add_le_add le_rfl (mul_le_mul_of_nonneg_right (by norm_num) hx)

theorem tailMass {x : ℝ} (hx : 0 < x) (h : x ≤ 1 / 40) :
    (1 + x / 10) ^ 8 - 1 < x :=
  calc
    _ = ((1 + x / 10) ^ 4) ^ 2 - 1 := by ring
    _ ≤ (1 + 0.402 * x) ^ 2 - 1 :=
      sub_le_sub (pow_le_pow_left₀ (by positivity) (fourth hx.le h) 2) le_rfl
    _ < x := by nlinarith [mul_le_mul_of_nonneg_left h hx.le]

theorem tailCross {x : ℝ} (hx : 0 < x) (h : x ≤ 1 / 40) :
    Cross 2 2 (1 + x / 10) (1 + x ^ 2 / 10) (1 + (x ^ 2) ^ 2 / 10) :=
  have h₂ : x ^ 2 ≤ (1 / 40 : ℝ) ^ 2 := pow_le_pow_left₀ hx.le h _
  have h₄ : x ^ 4 ≤ (1 / 40 : ℝ) ^ 4 := pow_le_pow_left₀ hx.le h _
  have cap : 1 + (x ^ 2) ^ 2 / 10 ≤ (1 + x ^ 4 / 40) ^ 4 := by
    linarith [show 0 ≤ x ^ 8 by positivity, show 0 ≤ x ^ 12 by positivity,
      show 0 ≤ x ^ 16 by positivity]
  have slack : (1 + x ^ 4 / 40) ^ 2 + (0.402 * x) ^ 2 < (1 + x ^ 2 / 10) ^ 2 := by
    linarith [mul_le_mul_of_nonneg_right h₂ (sq_nonneg x),
      mul_le_mul_of_nonneg_right h₄ (show 0 ≤ x ^ 4 by positivity), pow_pos hx 2]
  ⟨1 + x ^ 4 / 40, 0.402 * x, by positivity, by linarith [pow_pos hx 4],
    powerLower 4 1 (by positivity) (by decide) (by norm_num) (by simpa using cap),
    powerUpper 4 1 (by positivity) (by positivity) (by decide) (by norm_num)
      (by linarith [fourth hx.le h, pow_pos hx 4]),
    by norm_cast⟩

end CertifiedGaps.ProjectedCriterion
