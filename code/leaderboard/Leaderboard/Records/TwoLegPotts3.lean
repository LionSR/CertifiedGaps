/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.OddSeed.Record
public import Leaderboard.Models.TwoLegPotts3
public import Leaderboard.Chains.TwoLegPotts3

/-!
# Leaderboard records: two-leg 3-state quantum Potts ladder (odd seed `n₀ = 3`)

Seeded uniform spectral gap records for the periodic two-leg 3-state quantum Potts ladder
`Leaderboard.Models.TwoLegPotts3.model g` (`g > 0`) in the physical computational basis,
covering every even ring length `L ≥ 4` rungs (`2L` sites) via `HasSpatialMomentBoundsAll`.
-/

@[expose] public section

namespace Leaderboard.Records.TwoLegPotts3

open CertifiedGaps Leaderboard.Models.TwoLegPotts3

/-- Two-leg 3-state quantum Potts ladder, `g = 8`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_8 :
    Record.Seeded (model 8).spectrum 4 90270841e-7 (5 / 16) 3
      75606786e-10 45127089e-9 :=
  RPRing.seededAll (model 8) _ Chains.TwoLegPotts3.g_8_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- Two-leg 3-state quantum Potts ladder, `g = 7`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_7 :
    Record.Seeded (model 7).spectrum 4 8540938e-6 (3 / 8) 3
      11984347e-9 45896241e-9 :=
  RPRing.seededAll (model 7) _ Chains.TwoLegPotts3.g_7_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- Two-leg 3-state quantum Potts ladder, `g = 6`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_6 :
    Record.Seeded (model 6).spectrum 4 58968758e-7 (7 / 16) 3
      19564387e-9 6239237e-8 :=
  RPRing.seededAll (model 6) _ Chains.TwoLegPotts3.g_6_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- Two-leg 3-state quantum Potts ladder, `g = 5`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_5 :
    Record.Seeded (model 5).spectrum 4 36082481e-7 (9 / 16) 3
      37255661e-9 8921888e-8 :=
  RPRing.seededAll (model 5) _ Chains.TwoLegPotts3.g_5_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- Two-leg 3-state quantum Potts ladder, `g = 9/2`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_9_2 :
    Record.Seeded (model (9 / 2)).spectrum 4 23481457e-7 (5 / 8) 3
      52482879e-9 11992338e-8 :=
  RPRing.seededAll (model (9 / 2)) _ Chains.TwoLegPotts3.g_9_2_valid
    (hasSpatialMomentBoundsAll (by norm_num))

/-- Two-leg 3-state quantum Potts ladder, `g = 17/4`, odd seed `n₀ = 3`
rungs (`HasSpatialMomentBoundsAll` from the positive spatial transfer operator). -/
theorem g_17_4 :
    Record.Seeded (model (17 / 4)).spectrum 4 17072102e-7 (5 / 8) 3
      60473114e-9 14513026e-8 :=
  RPRing.seededAll (model (17 / 4)) _ Chains.TwoLegPotts3.g_17_4_valid
    (hasSpatialMomentBoundsAll (by norm_num))

end Leaderboard.Records.TwoLegPotts3
