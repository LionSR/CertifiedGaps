/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.XYZLadder
public import Leaderboard.Models.XYZLadder

/-!
# Records: the two-leg spin-½ XYZ ladder (physical basis, rung cells)

Every theorem below applies directly to `(model Jx Jy Jz Jperp).spectrum`, which is the exact
unrotated physical `Sᶻ`-basis spectrum of the periodic two-leg spin-½ XYZ ladder on `L` rungs
(see `Leaderboard.Models.XYZLadder.oc_eq` and `bondMatrix_eq`).
-/

@[expose] public section

namespace Leaderboard.Records.XYZLadder

open CertifiedGaps Leaderboard.Models.XYZLadder

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 4`. -/
theorem Jz_0_Jperp_4 :
    Record.Seeded (model 1 (1 / 2) 0 4).spectrum 4 2865603e-5 (9 / 4) 4
      11481169e-9 85443043e-10 :=
  RPRing.seeded (model 1 (1 / 2) 0 4) _ Chains.XYZLadder.Jz_0_Jperp_4_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 7/2`. -/
theorem Jz_0_Jperp_7_2 :
    Record.Seeded (model 1 (1 / 2) 0 (7 / 2)).spectrum 4 15959502e-6 (19 / 8) 4
      18070179e-9 17409456e-9 :=
  RPRing.seeded (model 1 (1 / 2) 0 (7 / 2)) _ Chains.XYZLadder.Jz_0_Jperp_7_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 3`. -/
theorem Jz_0_Jperp_3 :
    Record.Seeded (model 1 (1 / 2) 0 3).spectrum 4 10127085e-6 (11 / 4) 4
      32456369e-9 2129033e-8 :=
  RPRing.seeded (model 1 (1 / 2) 0 3) _ Chains.XYZLadder.Jz_0_Jperp_3_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 5/2`. -/
theorem Jz_0_Jperp_5_2 :
    Record.Seeded (model 1 (1 / 2) 0 (5 / 2)).spectrum 4 50684632e-7 (25 / 8) 4
      61494607e-9 37822873e-9 :=
  RPRing.seeded (model 1 (1 / 2) 0 (5 / 2)) _ Chains.XYZLadder.Jz_0_Jperp_5_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 2`. -/
theorem Jz_0_Jperp_2 :
    Record.Seeded (model 1 (1 / 2) 0 2).spectrum 4 20748981e-7 4 4
      13684549e-8 49697067e-9 :=
  RPRing.seeded (model 1 (1 / 2) 0 2) _ Chains.XYZLadder.Jz_0_Jperp_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 0`, `J⊥ = 15/8`. -/
theorem Jz_0_Jperp_15_8 :
    Record.Seeded (model 1 (1 / 2) 0 (15 / 8)).spectrum 4 14100882e-7 (35 / 8) 4
      17184743e-8 51553343e-9 :=
  RPRing.seeded (model 1 (1 / 2) 0 (15 / 8)) _ Chains.XYZLadder.Jz_0_Jperp_15_8_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 4`. -/
theorem Jz_1_4_Jperp_4 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) 4).spectrum 4 27863768e-6 (9 / 4) 4
      1199126e-8 85512718e-10 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) 4) _ Chains.XYZLadder.Jz_1_4_Jperp_4_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 7/2`. -/
theorem Jz_1_4_Jperp_7_2 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) (7 / 2)).spectrum 4 15566855e-6 (19 / 8) 4
      18936831e-9 17369264e-9 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) (7 / 2)) _ Chains.XYZLadder.Jz_1_4_Jperp_7_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 3`. -/
theorem Jz_1_4_Jperp_3 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) 3).spectrum 4 97928089e-7 (11 / 4) 4
      34152722e-9 21111263e-9 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) 3) _ Chains.XYZLadder.Jz_1_4_Jperp_3_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 5/2`. -/
theorem Jz_1_4_Jperp_5_2 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) (5 / 2)).spectrum 4 48865089e-7 (25 / 8) 4
      64895704e-9 37098153e-9 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) (5 / 2)) _ Chains.XYZLadder.Jz_1_4_Jperp_5_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 2`. -/
theorem Jz_1_4_Jperp_2 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) 2).spectrum 4 19117787e-7 (31 / 8) 4
      14117343e-8 55675133e-9 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) 2) _ Chains.XYZLadder.Jz_1_4_Jperp_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 1/4`, `J⊥ = 15/8`. -/
theorem Jz_1_4_Jperp_15_8 :
    Record.Seeded (model 1 (1 / 2) (1 / 4) (15 / 8)).spectrum 4 12649624e-7 (35 / 8) 4
      1814302e-7 4863508e-8 :=
  RPRing.seeded (model 1 (1 / 2) (1 / 4) (15 / 8)) _ Chains.XYZLadder.Jz_1_4_Jperp_15_8_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 3/2`, `J⊥ = 4`. -/
theorem Jz_3_2_Jperp_4 :
    Record.Seeded (model 1 (1 / 2) (3 / 2) 4).spectrum 4 55806438e-7 2 4
      603238e-7 29906086e-9 :=
  RPRing.seeded (model 1 (1 / 2) (3 / 2) 4) _ Chains.XYZLadder.Jz_3_2_Jperp_4_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 3/2`, `J⊥ = 7/2`. -/
theorem Jz_3_2_Jperp_7_2 :
    Record.Seeded (model 1 (1 / 2) (3 / 2) (7 / 2)).spectrum 4 33307138e-7 (9 / 4) 4
      96716404e-9 3883563e-8 :=
  RPRing.seeded (model 1 (1 / 2) (3 / 2) (7 / 2)) _ Chains.XYZLadder.Jz_3_2_Jperp_7_2_valid

/-- The two-leg spin-½ XYZ ladder, `Jₓ = 1`, `Jᵧ = 1/2`, `J_z = 3/2`, `J⊥ = 3`. -/
theorem Jz_3_2_Jperp_3 :
    Record.Seeded (model 1 (1 / 2) (3 / 2) 3).spectrum 4 15865643e-7 (21 / 8) 4
      16330731e-8 49277286e-9 :=
  RPRing.seeded (model 1 (1 / 2) (3 / 2) 3) _ Chains.XYZLadder.Jz_3_2_Jperp_3_valid

end Leaderboard.Records.XYZLadder
