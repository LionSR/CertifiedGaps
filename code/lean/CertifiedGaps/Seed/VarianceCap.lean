/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Tactic.Linarith

/-! Section III. Convert two-level variance inequalities into caps on one weight.
The spectral and variational inputs are explicit. -/

@[expose] public section

namespace CertifiedGaps.VarianceCap

open Real

/-- Temple's scalar inequality with a proposed positive displacement. -/
theorem temple {t gap r v : ℝ} (ht : 0 < t) (hg : t < gap)
    (hv : 0 ≤ v) (var : gap * r ≤ v) : r ≤ v / t :=
  (le_div_iff₀ ht).mpr (if hr : 0 ≤ r then
    (mul_comm _ _).trans_le ((mul_le_mul_of_nonneg_right hg.le hr).trans var)
    else (mul_nonpos_of_nonpos_of_nonneg (le_of_not_ge hr) ht.le).trans hv)

/-- In time, the two singlets would consume more than the remaining mass R. -/
theorem timeCap {e₀ e₁ μ b v t u a R : ℝ}
    (ht : 0 < t) (hv : 0 ≤ v)
    (var : (μ - e₀) * (e₁ - μ) ≤ v) (lo : u ≤ exp (-b * μ)) (hi : exp (-b * μ) ≤ a)
    (mass : exp (-b * e₀) + exp (-b * e₁) ≤ R)
    (test : R < a * exp t + u * exp (-(b ^ 2 * v / t))) :
    exp (-b * e₀) ≤ a * exp t :=
  le_of_not_gt fun over =>
    have h := (mul_le_mul_of_nonneg_right hi (exp_pos t).le).trans_lt over
    have hg : t < b * (μ - e₀) := by
      rw [← exp_add, exp_lt_exp] at h
      linarith
    have hvar : b * (μ - e₀) * (b * (e₁ - μ)) ≤ b ^ 2 * v := by
      linarith [mul_le_mul_of_nonneg_left var (sq_nonneg b)]
    have hr := temple ht hg (mul_nonneg (sq_nonneg b) hv) hvar
    have he : u * exp (-(b ^ 2 * v / t)) ≤ exp (-b * e₁) :=
      (mul_le_mul_of_nonneg_right lo (exp_pos _).le).trans
        (by rw [← exp_add, exp_le_exp]; linarith)
    test.not_ge ((add_le_add over.le he).trans mass)

/-- In space, only the positive part of the second eigenvalue is needed. -/
theorem spaceCap {l₀ l₁ η v t lo hi R : ℝ} {n : ℕ}
    (ht : 0 < t) (hv : 0 ≤ v) (hl : 0 ≤ l₀) (h₁ : lo ≤ η) (h₂ : η ≤ hi)
    (var : (l₀ - η) * (η - l₁) ≤ v)
    (mass : l₀ ^ n + max 0 l₁ ^ n ≤ R)
    (test : R < (hi + t) ^ n + max 0 (lo - v / t) ^ n) : l₀ ^ n ≤ (hi + t) ^ n :=
  le_of_not_gt fun over =>
    have hg : t < l₀ - η := by linarith [lt_of_pow_lt_pow_left₀ n hl over]
    have hr := temple ht hg hv var
    have he : max 0 (lo - v / t) ≤ max 0 l₁ := max_le_max le_rfl (by linarith)
    test.not_ge ((add_le_add over.le (pow_le_pow_left₀ (le_max_left _ _) he n)).trans mass)

end CertifiedGaps.VarianceCap
