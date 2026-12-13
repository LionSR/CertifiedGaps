import SpinTwo.Bounds

/-! Seven finite crossings and the entry tests of Section VII. -/
namespace SpinTwo

open Real

theorem row1 : Cross 1.5 1.5 1.068 1.0501251 1.030262 := by
  apply crossOfBounds 1.013338458 0.1462004306 1.0200742574 0.0559014378 9 3 2 <;> norm_num

theorem row2 : Cross 1.5 1.5 1.0501251 1.030262 1.0133974 := by
  apply crossOfBounds 1.0059323934 0.1103969432 1.0089117746 0.0366805275 9 3 2 <;> norm_num

theorem row3 : Cross 1.5 1.5 1.030262 1.0133974 1.0037288 := by
  apply crossOfBounds 1.0016555313 0.0677250261 1.0024843245 0.0176247828 9 3 2 <;> norm_num

theorem row4 : Cross 1.5 1.5 1.0133974 1.0037288 1.0005254 := by
  apply crossOfBounds 1.0002334771 0.0301633624 1.0003502361 0.0052386530 9 3 2 <;> norm_num

theorem row5 : Cross 1.5 1.5 1.0037288 1.0005254 1.0000273 := by
  apply crossOfBounds 1.0000121333 0.0083972253 1.0000182001 0.0007694913 9 3 2 <;> norm_num

theorem row6 : Cross 1.5 1.5 1.0005254 1.0000273 (1 + 0.0000042 / 10) := by
  apply crossOfBounds 1.0000001867 0.0011823516 1.0000002801 0.0000406556 9 3 2 <;> norm_num

theorem row7 : Cross 1.5 2 1.0000273 (1 + 0.0000042 / 10) (1 + 0.0000042 ^ 2 / 10) := by
  apply crossOfBounds 1.0000000001 0.0000819023 1.0000000002 0.0000007413 12 2 1 <;> norm_num

theorem entry0 : Entry 256 1.068 :=
  entryOfBounds (d := 0.435958504) (y := 2.12) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 15 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry1 : Entry 384 1.0501251 :=
  entryOfBounds (d := 0.308656646) (y := 3.01) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 22 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry2 : Entry 576 1.030262 :=
  entryOfBounds (d := 0.178181637) (y := 5.21) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 33 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry3 : Entry 864 1.0133974 :=
  entryOfBounds (d := 0.075941903) (y := 11.6) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 49 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry4 : Entry 1296 1.0037288 :=
  entryOfBounds (d := 0.020681212) (y := 38.52) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 73 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry5 : Entry 1944 1.0005254 :=
  entryOfBounds (d := 0.002893119) (y := 245.05) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 110 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem entry6 : Entry 2916 1.0000273 :=
  entryOfBounds (d := 0.00015016) (y := 3835.98) (by norm_num) (by norm_num) (by norm_num)
    (expUpper 165 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num))
    (by norm_num)

theorem tailStart : (0.0000042 : ℝ) ≤ exp (-(beta 4374 / 100)) :=
  have h : exp (beta 4374 / 100) ≤ 235000 :=
    expUpper 247 20 (by norm_num) (by decide) (by norm_num [beta]) (by norm_num)
  ((le_div_iff₀ (exp_pos (beta 4374 / 100))).mpr
    ((mul_le_mul_of_nonneg_left h (by norm_num : (0 : ℝ) ≤ 0.0000042)).trans
      (by norm_num))).trans_eq ((one_div _).trans (exp_neg _).symm)

end SpinTwo
