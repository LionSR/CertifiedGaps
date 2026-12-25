/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.Potts5
public import Leaderboard.Models.Potts5

/-!
# Records: the 5-state quantum Potts chain (physical computational basis)

Every theorem below applies directly to `(model g).spectrum`, which is the exact physical-basis
spectrum of the periodic 5-state quantum Potts chain on `L` sites (see
`Leaderboard.Models.Potts5.oc_eq` and `bondMatrix_eq`).
-/

@[expose] public section

namespace Leaderboard.Records.Potts5

open CertifiedGaps Leaderboard.Models.Potts5

/-- The 5-state quantum Potts chain, `g = 4`. -/
theorem g_4 :
    Record.Seeded (model 4).spectrum 4 51187014e-6 (1 / 2) 4 208229e-8 830517e-8 :=
  RPRing.seeded (model 4) _ Chains.Potts5.g_4_valid

/-- The 5-state quantum Potts chain, `g = 7/2`. -/
theorem g_7_2 :
    Record.Seeded (model (7 / 2)).spectrum 4 32100617e-6 (9 / 16) 4 377849e-8 1290398e-8 :=
  RPRing.seeded (model (7 / 2)) _ Chains.Potts5.g_7_2_valid

/-- The 5-state quantum Potts chain, `g = 3`. -/
theorem g_3 :
    Record.Seeded (model 3).spectrum 4 164445e-4 (5 / 8) 4 745337e-8 2449548e-8 :=
  RPRing.seeded (model 3) _ Chains.Potts5.g_3_valid

/-- The 5-state quantum Potts chain, `g = 5/2`. -/
theorem g_5_2 :
    Record.Seeded (model (5 / 2)).spectrum 4 72191247e-7 (23 / 32) 4 1737303e-8 5177151e-8 :=
  RPRing.seeded (model (5 / 2)) _ Chains.Potts5.g_5_2_valid

/-- The 5-state quantum Potts chain, `g = 9/4`. -/
theorem g_9_4 :
    Record.Seeded (model (9 / 4)).spectrum 4 42126164e-7 (25 / 32) 4 288942e-7 8116458e-8 :=
  RPRing.seeded (model (9 / 4)) _ Chains.Potts5.g_9_4_valid

/-- The 5-state quantum Potts chain, `g = 2`. -/
theorem g_2 :
    Record.Seeded (model 2).spectrum 4 21301714e-7 (29 / 32) 4 5349014e-8 12865604e-8 :=
  RPRing.seeded (model 2) _ Chains.Potts5.g_2_valid

end Leaderboard.Records.Potts5
