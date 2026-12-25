/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.Convex.SpecificFunctions.Basic
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.GCongr

/-! Rational witnesses for the real inequalities of Paper V, Sections VII and VIII. -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedCriterion

open Real

/-- Clear a positive denominator by taking a natural power. -/
theorem clearPower {x p : ℝ} (hx : 0 ≤ x) (m n : ℕ) (e : p * n = m) :
    (x ^ p) ^ n = x ^ m := by
  rw [← rpow_mul_natCast hx, e, rpow_natCast]

theorem powerUpper {x p y : ℝ} (m n : ℕ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hn : 0 < n) (e : p * n = m) (h : x ^ m ≤ y ^ n) : x ^ p ≤ y :=
  le_of_pow_le_pow_left₀ hn.ne' hy ((clearPower hx m n e).trans_le h)

theorem powerLower {x p y : ℝ} (m n : ℕ) (hx : 0 ≤ x)
    (hn : 0 < n) (e : p * n = m) (h : y ^ n ≤ x ^ m) : y ≤ x ^ p :=
  le_of_pow_le_pow_left₀ hn.ne' (rpow_nonneg hx p) (h.trans_eq (clearPower hx m n e).symm)

/-- Bound an exponential on a grid using mathlib's rigorous upper bound for e. -/
theorem expUpper {x y : ℝ} (m n : ℕ) (hy : 0 ≤ y) (hn : 0 < n)
    (e : n * x ≤ m) (h : (2.719 : ℝ) ^ m ≤ y ^ n) : exp x ≤ y :=
  le_of_pow_le_pow_left₀ hn.ne' hy <| calc
    exp x ^ n = exp (n * x) := (exp_natCast_mul n x).symm
    _ ≤ exp (m * (1 : ℝ)) := exp_le_exp.mpr (by simpa using e)
    _ = exp 1 ^ m := exp_natCast_mul m 1
    _ ≤ 2.719 ^ m := pow_le_pow_left₀ (exp_pos _).le (exp_one_lt_d9.le.trans (by norm_num)) _
    _ ≤ y ^ n := h

/-- A feasible cap and residual for three successive bounds. -/
def Cross (p r u v w : ℝ) : Prop :=
  ∃ c d : ℝ, 0 ≤ d ∧ d ≤ c ∧ w ≤ c ^ (p * r) ∧ u ^ (p * r) ≤ c + d ∧
    c ^ p + d ^ p < v ^ r

/-- Inverse temperature at a length scale measured in sites. -/
def beta (n : ℝ) := 9 * n / 32

/-- Enough room to detect a singlet up to length 5.5 n. -/
def Entry (n u : ℝ) : Prop := u ^ (5.5 : ℝ) - 1 < exp (-(beta n / 100))

theorem entryOfBounds {n u d y : ℝ} (hu : 0 ≤ u) (hd : 0 ≤ d)
    (hu' : u ^ 11 ≤ (1 + d) ^ 2) (he : exp (beta n / 100) ≤ y)
    (h : d * y < 1) : Entry n u :=
  have h₁ : u ^ (5.5 : ℝ) ≤ 1 + d :=
    powerUpper 11 2 hu (by positivity) (by decide) (by norm_num) hu'
  have h₂ : d < exp (-(beta n / 100)) :=
    ((lt_div_iff₀ (exp_pos (beta n / 100))).mpr
      ((mul_le_mul_of_nonneg_left he hd).trans_lt h)).trans_eq ((one_div _).trans (exp_neg _).symm)
  (sub_le_iff_le_add'.mpr h₁).trans_lt h₂

/-- Only polynomial comparisons remain once the four intermediate ceilings are given. -/
theorem crossOfBounds {r u v w : ℝ} (c d a b : ℝ) (m k l : ℕ)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (hdc : d ≤ c) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hm : 1.5 * r * 4 = m) (hk : r * l = k)
    (hw : w ^ 4 ≤ c ^ m) (hs : u ^ m ≤ (c + d) ^ 4)
    (hca : c ^ 3 ≤ a ^ 2) (hdb : d ^ 3 ≤ b ^ 2)
    (hv' : (a + b) ^ l < v ^ k) : Cross 1.5 r u v w :=
  ⟨c, d, hd, hdc, powerLower m 4 hc (by decide) hm hw,
   powerUpper m 4 hu (by positivity) (by decide) hm hs,
   (add_le_add (powerUpper 3 2 hc ha (by decide) (by norm_num) hca)
     (powerUpper 3 2 hd hb (by decide) (by norm_num) hdb)).trans_lt
     (lt_of_pow_lt_pow_left₀ l (rpow_nonneg hv r)
       (hv'.trans_eq (clearPower hv k l hk).symm))⟩

end CertifiedGaps.ProjectedCriterion
