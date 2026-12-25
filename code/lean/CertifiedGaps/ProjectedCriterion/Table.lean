/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.Bounds

/-! Seven finite crossings and the entry tests of Section VII. -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedCriterion

open Real

/-- After the seventh comparison, square the residual at each step. -/
def weight : ℕ → ℝ
  | 0 => 0.0000042
  | j + 1 => weight j ^ 2

/-- Upper envelope for the rescaled traces. -/
def U : ℕ → ℝ
  | 0 => 1.068
  | 1 => 1.0501251
  | 2 => 1.030262
  | 3 => 1.0133974
  | 4 => 1.0037288
  | 5 => 1.0005254
  | 6 => 1.0000273
  | j + 7 => 1 + weight j / 10

theorem row1 : Cross 1.5 1.5 (U 0) (U 1) (U 2) := by
  apply crossOfBounds 1.013338458 0.1462004306 1.0200742574 0.0559014378 9 3 2 <;>
    norm_num [U, weight]

theorem row2 : Cross 1.5 1.5 (U 1) (U 2) (U 3) := by
  apply crossOfBounds 1.0059323934 0.1103969432 1.0089117746 0.0366805275 9 3 2 <;>
    norm_num [U, weight]

theorem row3 : Cross 1.5 1.5 (U 2) (U 3) (U 4) := by
  apply crossOfBounds 1.0016555313 0.0677250261 1.0024843245 0.0176247828 9 3 2 <;>
    norm_num [U, weight]

theorem row4 : Cross 1.5 1.5 (U 3) (U 4) (U 5) := by
  apply crossOfBounds 1.0002334771 0.0301633624 1.0003502361 0.0052386530 9 3 2 <;>
    norm_num [U, weight]

theorem row5 : Cross 1.5 1.5 (U 4) (U 5) (U 6) := by
  apply crossOfBounds 1.0000121333 0.0083972253 1.0000182001 0.0007694913 9 3 2 <;>
    norm_num [U, weight]

theorem row6 : Cross 1.5 1.5 (U 5) (U 6) (U 7) := by
  apply crossOfBounds 1.0000001867 0.0011823516 1.0000002801 0.0000406556 9 3 2 <;>
    norm_num [U, weight]

theorem row7 : Cross 1.5 2 (U 6) (U 7) (U 8) := by
  apply crossOfBounds 1.0000000001 0.0000819023 1.0000000002 0.0000007413 12 2 1 <;>
    norm_num [U, weight]

theorem entry0 : Entry 256 (U 0) :=
  entryOfBounds (d := 0.435958504) (y := 2.12) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 15 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry1 : Entry 384 (U 1) :=
  entryOfBounds (d := 0.308656646) (y := 3.01) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 22 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry2 : Entry 576 (U 2) :=
  entryOfBounds (d := 0.178181637) (y := 5.21) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 33 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry3 : Entry 864 (U 3) :=
  entryOfBounds (d := 0.075941903) (y := 11.6) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 49 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry4 : Entry 1296 (U 4) :=
  entryOfBounds (d := 0.020681212) (y := 38.52) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 73 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry5 : Entry 1944 (U 5) :=
  entryOfBounds (d := 0.002893119) (y := 245.05) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 110 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry6 : Entry 2916 (U 6) :=
  entryOfBounds (d := 0.00015016) (y := 3835.98) (by norm_num [U]) (by norm_num)
    (by norm_num [U])
    (expUpper 165 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem tailStart : (0.0000042 : ℝ) ≤ exp (-(beta 4374 / 100)) :=
  have h : exp (beta 4374 / 100) ≤ 235000 :=
    expUpper 247 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num)
  ((le_div_iff₀ (exp_pos (beta 4374 / 100))).mpr
    ((mul_le_mul_of_nonneg_left h (by norm_num : (0 : ℝ) ≤ 0.0000042)).trans
      (by norm_num))).trans_eq ((one_div _).trans (exp_neg _).symm)

end CertifiedGaps.ProjectedCriterion
