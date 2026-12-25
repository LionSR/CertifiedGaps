/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.Table
public import CertifiedGaps.ProjectedCriterion.Tail

/-! Scale j has length N j and inverse temperature beta (N j). -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedCriterion

open Real

def ratio (j : ℕ) : ℝ := if j < 7 then 1.5 else 2

def N : ℕ → ℝ
  | 0 => 256
  | j + 1 => N j * ratio j

theorem ratioBounds (j : ℕ) : 1.5 ≤ ratio j ∧ ratio j ≤ 2 :=
  if h : j < 7 then by norm_num [ratio, h] else by norm_num [ratio, h]

theorem ratioPos (j : ℕ) : 0 < ratio j :=
  lt_of_lt_of_le (by norm_num) (ratioBounds j).1

theorem growth : ∀ j : ℕ, (j : ℝ) + 256 ≤ N j
  | 0 => by norm_num [N]
  | j + 1 => calc
    _ ≤ ((j : ℝ) + 256) * 1.5 := by linarith [Nat.cast_succ (R := ℝ) j]
    _ ≤ N j * ratio j :=
      mul_le_mul (growth j) (ratioBounds j).1 (by norm_num) (by linarith [growth j])

theorem nPos (j : ℕ) : 0 < N j := lt_of_lt_of_le (by positivity) (growth j)

theorem weightBounds : ∀ j, 0 < weight j ∧ weight j ≤ 1 / 40
  | 0 => by norm_num [weight]
  | j + 1 => ⟨pow_pos (weightBounds j).1 _,
    (pow_le_pow_left₀ (weightBounds j).1.le (weightBounds j).2 2).trans (by norm_num)⟩

theorem crosses : ∀ j, Cross (ratio j) (ratio (j + 1)) (U j) (U (j + 1)) (U (j + 2))
  | 0 => row1
  | 1 => row2
  | 2 => row3
  | 3 => row4
  | 4 => row5
  | 5 => row6
  | 6 => row7
  | j + 7 => by
    simpa [ratio, U, weight, show ¬j + 7 + 1 < 7 by omega] using
      tailCross (weightBounds j).1 (weightBounds j).2

theorem uLower : ∀ j, 1 ≤ U j
  | 0 => by norm_num [U]
  | 1 => by norm_num [U]
  | 2 => by norm_num [U]
  | 3 => by norm_num [U]
  | 4 => by norm_num [U]
  | 5 => by norm_num [U]
  | 6 => by norm_num [U]
  | j + 7 => le_add_of_nonneg_right (div_nonneg (weightBounds j).1.le (by norm_num))

theorem uPos (j : ℕ) : 0 < U j := zero_lt_one.trans_le (uLower j)

theorem weightExp : ∀ j, weight j ≤ exp (-(beta (N (j + 7)) / 100))
  | 0 => by convert tailStart using 2 <;> norm_num [N, ratio, beta, weight]
  | j + 1 => calc
    _ ≤ exp (-(beta (N (j + 7)) / 100)) ^ 2 :=
      pow_le_pow_left₀ (weightBounds j).1.le (weightExp j) _
    _ = exp (2 * -(beta (N (j + 7)) / 100)) := by simpa using
      (exp_natCast_mul 2 (-(beta (N (j + 7)) / 100))).symm
    _ = _ := congrArg exp (by
      simp only [N, ratio, beta, ite_eq_right (show ¬j + 7 < 7 by omega)]
      ring)

theorem entries : ∀ j, Entry (N j) (U j)
  | 0 => by convert entry0 using 1; norm_num [N, ratio]
  | 1 => by convert entry1 using 1; norm_num [N, ratio]
  | 2 => by convert entry2 using 1; norm_num [N, ratio]
  | 3 => by convert entry3 using 1; norm_num [N, ratio]
  | 4 => by convert entry4 using 1; norm_num [N, ratio]
  | 5 => by convert entry5 using 1; norm_num [N, ratio]
  | 6 => by convert entry6 using 1; norm_num [N, ratio]
  | j + 7 =>
    have h : U (j + 7) ^ (5.5 : ℝ) ≤ U (j + 7) ^ 8 :=
      (rpow_le_rpow_of_exponent_le (uLower (j + 7))
        (by norm_num : (5.5 : ℝ) ≤ (↑(8 : ℕ) : ℝ))).trans_eq
        (rpow_natCast _ _)
    (sub_le_sub h le_rfl).trans_lt
      ((tailMass (weightBounds j).1 (weightBounds j).2).trans_le (weightExp j))

/-- Cover a length by the last scale whose lower endpoint is at most L. -/
theorem cover {a L : ℝ} (ha : 1 ≤ a) (hL : a * 256 ≤ L) :
    ∃ j, a ≤ L / N j ∧ L / N j ≤ 2 * a :=
  have hex : ∃ j, L < a * N j :=
    let ⟨j, hj⟩ := exists_nat_gt L
    ⟨j, (hj.trans_le (by linarith [growth j] : (j : ℝ) ≤ N j)).trans_le
      (le_mul_of_one_le_left (nPos j).le ha)⟩
  let k := Nat.find hex
  have hk : L < a * N k := Nat.find_spec hex
  have h0 : k ≠ 0 := fun h => (not_lt.mpr hL) (h ▸ hk : L < a * N 0)
  let j := k - 1
  have hj : j < k := by omega
  have he : k = j + 1 := by omega
  have h₁ : a * N j ≤ L := le_of_not_gt (Nat.find_min hex hj)
  have h₂ : L < a * (N j * ratio j) := (he ▸ hk : L < a * N (j + 1))
  have hr := mul_le_mul_of_nonneg_left (ratioBounds j).2
    (mul_nonneg (zero_le_one.trans ha) (nPos j).le)
  ⟨j, (le_div_iff₀ (nPos j)).mpr h₁, (div_le_iff₀ (nPos j)).mpr
    (h₂.le.trans (by linarith))⟩

end CertifiedGaps.ProjectedCriterion
