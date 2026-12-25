/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Models.XYField
public import Leaderboard.Chains.XYField

/-! # Records: the XY chain in a field -/

@[expose] public section

namespace Leaderboard.Records.XYField

open CertifiedGaps Leaderboard.Models.XYField

/-- The XY chain in a field, `J_x = -1`, `J_y = 1/4`, `h = 1` (free fermions). -/
theorem Jx_m1_Jy_1_4_h_1 :
    Record.Seeded (model (-1) (1 / 4) 1).spectrum 128 952665910 (189 / 4) 128 1347529e-16
      44330058e-17 :=
  RPRing.seeded (model (-1) (1 / 4) 1) _ Chains.XYField.Jx_m1_Jy_1_4_h_1_valid

/-- The XY chain in a field, `J_x = -1`, `J_y = 1/2`, `h = 1` (free fermions). -/
theorem Jx_m1_Jy_1_2_h_1 :
    Record.Seeded (model (-1) (1 / 2) 1).spectrum 128 4609972000000000 (157 / 4) 128
      23271068e-24 93710856e-24 :=
  RPRing.seeded (model (-1) (1 / 2) 1) _ Chains.XYField.Jx_m1_Jy_1_2_h_1_valid

/-- The XY chain in a field, `J_x = -1`, `J_y = 1`, `h = 1` (free fermions). -/
theorem Jx_m1_Jy_1_h_1 :
    Record.Seeded (model (-1) 1 1).spectrum 128 3167583900000000000000000 (121 / 4) 128
      22848453e-33 14063192e-32 :=
  RPRing.seeded (model (-1) 1 1) _ Chains.XYField.Jx_m1_Jy_1_h_1_valid

end Leaderboard.Records.XYField
