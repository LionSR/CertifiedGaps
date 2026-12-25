/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.FrustratedXXZLadder
public import Leaderboard.Models.FrustratedXXZLadder

/-! # Records: the frustrated two-leg spin-1/2 XXZ ladder (rung cells) -/

@[expose] public section

namespace Leaderboard.Records.FrustratedXXZLadder

open CertifiedGaps Leaderboard.Models.FrustratedXXZLadder

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 0`, `J⊥ = 4`. -/
theorem Jx_1_2_D_0_Jp_4 :
    Record.Seeded (model (1 / 2) 0 4).spectrum
      4 14260058e-6 4 4 20191113e-9 19294653e-9 :=
  RPRing.seeded (model (1 / 2) 0 4) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_0_Jp_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 0`, `J⊥ = 3`. -/
theorem Jx_1_2_D_0_Jp_3 :
    Record.Seeded (model (1 / 2) 0 3).spectrum
      4 51495171e-7 5 4 59042181e-9 39369362e-9 :=
  RPRing.seeded (model (1 / 2) 0 3) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_0_Jp_3_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 0`, `J⊥ = 5/2`. -/
theorem Jx_1_2_D_0_Jp_5_2 :
    Record.Seeded (model (1 / 2) 0 (5 / 2)).spectrum
      4 25066487e-7 6 4 11707751e-8 50159262e-9 :=
  RPRing.seeded (model (1 / 2) 0 (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_0_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 0`, `J⊥ = 9/4`. -/
theorem Jx_1_2_D_0_Jp_9_4 :
    Record.Seeded (model (1 / 2) 0 (9 / 4)).spectrum
      4 1368665e-6 (55 / 8) 4 17478497e-8 50530924e-9 :=
  RPRing.seeded (model (1 / 2) 0 (9 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_0_Jp_9_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 1/2`, `J⊥ = 3`. -/
theorem Jx_1_2_D_1_2_Jp_3 :
    Record.Seeded (model (1 / 2) (1 / 2) 3).spectrum
      4 1655557e-5 (29 / 8) 4 19380378e-9 14664302e-9 :=
  RPRing.seeded (model (1 / 2) (1 / 2) 3) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_1_2_Jp_3_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 1/2`, `J⊥ = 5/2`. -/
theorem Jx_1_2_D_1_2_Jp_5_2 :
    Record.Seeded (model (1 / 2) (1 / 2) (5 / 2)).spectrum
      4 76444521e-7 4 4 40412369e-9 29445801e-9 :=
  RPRing.seeded (model (1 / 2) (1 / 2) (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_1_2_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 1/2`, `J⊥ = 2`. -/
theorem Jx_1_2_D_1_2_Jp_2 :
    Record.Seeded (model (1 / 2) (1 / 2) 2).spectrum
      4 28906189e-7 (19 / 4) 4 1042791e-7 47781619e-9 :=
  RPRing.seeded (model (1 / 2) (1 / 2) 2) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_1_2_Jp_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 2`, `J⊥ = 3`. -/
theorem Jx_1_2_D_2_Jp_3 :
    Record.Seeded (model (1 / 2) 2 3).spectrum
      4 79303921e-7 (19 / 8) 4 37460862e-9 30388416e-9 :=
  RPRing.seeded (model (1 / 2) 2 3) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_2_Jp_3_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 2`, `J⊥ = 5/2`. -/
theorem Jx_1_2_D_2_Jp_5_2 :
    Record.Seeded (model (1 / 2) 2 (5 / 2)).spectrum
      4 38885758e-7 (11 / 4) 4 76435293e-9 47162429e-9 :=
  RPRing.seeded (model (1 / 2) 2 (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_2_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 2`, `J⊥ = 9/4`. -/
theorem Jx_1_2_D_2_Jp_9_4 :
    Record.Seeded (model (1 / 2) 2 (9 / 4)).spectrum
      4 24864108e-7 (25 / 8) 4 11764844e-8 50539144e-9 :=
  RPRing.seeded (model (1 / 2) 2 (9 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_2_Jp_9_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 3`, `J⊥ = 4`. -/
theorem Jx_1_2_D_3_Jp_4 :
    Record.Seeded (model (1 / 2) 3 4).spectrum
      4 58482213e-7 (7 / 4) 4 47288382e-9 41830944e-9 :=
  RPRing.seeded (model (1 / 2) 3 4) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_3_Jp_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 3`, `J⊥ = 7/2`. -/
theorem Jx_1_2_D_3_Jp_7_2 :
    Record.Seeded (model (1 / 2) 3 (7 / 2)).spectrum
      4 36175049e-7 2 4 78261258e-9 53266338e-9 :=
  RPRing.seeded (model (1 / 2) 3 (7 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_3_Jp_7_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1/2`, `Δ = 3`, `J⊥ = 3`. -/
theorem Jx_1_2_D_3_Jp_3 :
    Record.Seeded (model (1 / 2) 3 3).spectrum
      4 1882086e-6 (5 / 2) 4 14233592e-8 56285049e-9 :=
  RPRing.seeded (model (1 / 2) 3 3) _
    Chains.FrustratedXXZLadder.Jx_1_2_D_3_Jp_3_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 0`, `J⊥ = 5/2`. -/
theorem Jx_1_D_0_Jp_5_2 :
    Record.Seeded (model 1 0 (5 / 2)).spectrum
      4 38900764e-4 10 4 7583111e-15 1194057e-10 :=
  RPRing.seeded (model 1 0 (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_D_0_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 0`, `J⊥ = 2`. -/
theorem Jx_1_D_0_Jp_2 :
    Record.Seeded (model 1 0 2).spectrum
      4 230818e-2 12 4 31341341e-13 20058385e-11 :=
  RPRing.seeded (model 1 0 2) _
    Chains.FrustratedXXZLadder.Jx_1_D_0_Jp_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 0`, `J⊥ = 7/4`. -/
theorem Jx_1_D_0_Jp_7_4 :
    Record.Seeded (model 1 0 (7 / 4)).spectrum
      4 36894346e-6 12 4 12737434e-9 10414956e-10 :=
  RPRing.seeded (model 1 0 (7 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_D_0_Jp_7_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 1/2`, `J⊥ = 5/2`. -/
theorem Jx_1_D_1_2_Jp_5_2 :
    Record.Seeded (model 1 (1 / 2) (5 / 2)).spectrum
      4 3027999e-1 9 4 6354398e-15 153308e-11 :=
  RPRing.seeded (model 1 (1 / 2) (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_D_1_2_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 1/2`, `J⊥ = 2`. -/
theorem Jx_1_D_1_2_Jp_2 :
    Record.Seeded (model 1 (1 / 2) 2).spectrum
      4 42280353e-3 10 4 18989314e-14 10949925e-12 :=
  RPRing.seeded (model 1 (1 / 2) 2) _
    Chains.FrustratedXXZLadder.Jx_1_D_1_2_Jp_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 1/2`, `J⊥ = 7/4`. -/
theorem Jx_1_D_1_2_Jp_7_4 :
    Record.Seeded (model 1 (1 / 2) (7 / 4)).spectrum
      4 27454933e-4 12 4 17681645e-11 10194654e-12 :=
  RPRing.seeded (model 1 (1 / 2) (7 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_D_1_2_Jp_7_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 2`, `J⊥ = 5/2`. -/
theorem Jx_1_D_2_Jp_5_2 :
    Record.Seeded (model 1 2 (5 / 2)).spectrum
      4 10748708e-1 7 4 7221616e-15 43077781e-14 :=
  RPRing.seeded (model 1 2 (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_D_2_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 2`, `J⊥ = 2`. -/
theorem Jx_1_D_2_Jp_2 :
    Record.Seeded (model 1 2 2).spectrum
      4 1673471 9 4 8011739e-15 27596914e-14 :=
  RPRing.seeded (model 1 2 2) _
    Chains.FrustratedXXZLadder.Jx_1_D_2_Jp_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 2`, `J⊥ = 7/4`. -/
theorem Jx_1_D_2_Jp_7_4 :
    Record.Seeded (model 1 2 (7 / 4)).spectrum
      4 24393075e-2 12 4 20233686e-13 51887809e-15 :=
  RPRing.seeded (model 1 2 (7 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_D_2_Jp_7_4_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 3`, `J⊥ = 5/2`. -/
theorem Jx_1_D_3_Jp_5_2 :
    Record.Seeded (model 1 3 (5 / 2)).spectrum
      4 10484939e-1 7 4 9845906e-15 44110046e-14 :=
  RPRing.seeded (model 1 3 (5 / 2)) _
    Chains.FrustratedXXZLadder.Jx_1_D_3_Jp_5_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 3`, `J⊥ = 2`. -/
theorem Jx_1_D_3_Jp_2 :
    Record.Seeded (model 1 3 2).spectrum
      4 15964659e-1 9 4 112573e-13 28864419e-14 :=
  RPRing.seeded (model 1 3 2) _
    Chains.FrustratedXXZLadder.Jx_1_D_3_Jp_2_valid

/-- The frustrated two-leg XXZ ladder, `Jx = 1`, `Δ = 3`, `J⊥ = 7/4`. -/
theorem Jx_1_D_3_Jp_7_4 :
    Record.Seeded (model 1 3 (7 / 4)).spectrum
      4 57640459e-3 12 4 86393962e-13 68664745e-15 :=
  RPRing.seeded (model 1 3 (7 / 4)) _
    Chains.FrustratedXXZLadder.Jx_1_D_3_Jp_7_4_valid

end Leaderboard.Records.FrustratedXXZLadder
