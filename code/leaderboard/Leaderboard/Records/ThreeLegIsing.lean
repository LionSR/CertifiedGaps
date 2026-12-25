/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.OddSeed.Record
public import Leaderboard.Chains.ThreeLegIsing
public import Leaderboard.Models.ThreeLegIsing

/-! # Records: the three-leg transverse-field Ising ladder (open rungs, odd seed `n₀ = 3`) -/

@[expose] public section

namespace Leaderboard.Records.ThreeLegIsing

open CertifiedGaps Leaderboard.Models.ThreeLegIsing

/-- The three-leg transverse-field Ising ladder, `g = 10`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_10 :
    Record.Seeded (model 10).spectrum 4 12310704e-6 (13 / 32) 3 95880279e-10 32298345e-9 :=
  RPRing.seededAll (model 10) _ Chains.ThreeLegIsing.g_10_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- The three-leg transverse-field Ising ladder, `g = 8`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_8 :
    Record.Seeded (model 8).spectrum 4 68717513e-7 (1 / 2) 3 18760341e-9 53773457e-9 :=
  RPRing.seededAll (model 8) _ Chains.ThreeLegIsing.g_8_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- The three-leg transverse-field Ising ladder, `g = 7`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_7 :
    Record.Seeded (model 7).spectrum 4 42055058e-7 (17 / 32) 3 2668214e-8 8239864e-8 :=
  RPRing.seededAll (model 7) _ Chains.ThreeLegIsing.g_7_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- The three-leg transverse-field Ising ladder, `g = 6`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_6 :
    Record.Seeded (model 6).spectrum 4 25647421e-7 (5 / 8) 3 43427361e-9 11656246e-8 :=
  RPRing.seededAll (model 6) _ Chains.ThreeLegIsing.g_6_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- The three-leg transverse-field Ising ladder, `g = 11/2`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_11_2 :
    Record.Seeded (model (11 / 2)).spectrum 4 18181017e-7 (23 / 32) 3 5948816e-8 14005666e-8 :=
  RPRing.seededAll (model (11 / 2)) _ Chains.ThreeLegIsing.g_11_2_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- The three-leg transverse-field Ising ladder, `g = 21/4`, with the odd seed
`n₀ = 3` rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_21_4 :
    Record.Seeded (model (21 / 4)).spectrum 4 13483774e-7 (3 / 4) 3 68596893e-9 15909239e-8 :=
  RPRing.seededAll (model (21 / 4)) _ Chains.ThreeLegIsing.g_21_4_valid
    (hasSpatialMomentBoundsAll (by norm_num))

end Leaderboard.Records.ThreeLegIsing
