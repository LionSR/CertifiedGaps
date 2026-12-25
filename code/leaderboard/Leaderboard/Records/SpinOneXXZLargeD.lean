/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.SpinOneXXZLargeD
public import Leaderboard.Models.SpinOneXXZLargeD

/-! # Records: the spin-1 XXZ chain with single-ion anisotropy (Cartesian basis) -/

@[expose] public section

namespace Leaderboard.Records.SpinOneXXZLargeD

open CertifiedGaps Leaderboard.Models.SpinOneXXZLargeD

/-- Spin-1 XXZ-D chain, `Δ = 0`, `D = 6`. -/
theorem Delta_0_D_6 :
    Record.Seeded (model 0 6).spectrum 6 18862526e-6 (13 / 8) 6
      56477495e-10 21893246e-9 :=
  RPRing.seeded (model 0 6) _ Chains.SpinOneXXZLargeD.Delta_0_D_6_valid

/-- Spin-1 XXZ-D chain, `Δ = 0`, `D = 5`. -/
theorem Delta_0_D_5 :
    Record.Seeded (model 0 5).spectrum 6 77203944e-7 (15 / 8) 6
      14980234e-9 49433279e-9 :=
  RPRing.seeded (model 0 5) _ Chains.SpinOneXXZLargeD.Delta_0_D_5_valid

/-- Spin-1 XXZ-D chain, `Δ = 0`, `D = 4`. -/
theorem Delta_0_D_4 :
    Record.Seeded (model 0 4).spectrum 6 23333775e-7 (19 / 8) 6
      48387442e-9 12282126e-8 :=
  RPRing.seeded (model 0 4) _ Chains.SpinOneXXZLargeD.Delta_0_D_4_valid

/-- Spin-1 XXZ-D chain, `Δ = 0`, `D = 15/4`. -/
theorem Delta_0_D_15_4 :
    Record.Seeded (model 0 (15 / 4)).spectrum 6 13779155e-7 (21 / 8) 6
      68127084e-9 15787923e-8 :=
  RPRing.seeded (model 0 (15 / 4)) _ Chains.SpinOneXXZLargeD.Delta_0_D_15_4_valid

/-- Spin-1 XXZ-D chain, `Δ = 1/2`, `D = 6`. -/
theorem Delta_1_2_D_6 :
    Record.Seeded (model (1 / 2) 6).spectrum 6 176245e-4 (13 / 8) 6
      63835748e-10 23204705e-9 :=
  RPRing.seeded (model (1 / 2) 6) _ Chains.SpinOneXXZLargeD.Delta_1_2_D_6_valid

/-- Spin-1 XXZ-D chain, `Δ = 1/2`, `D = 5`. -/
theorem Delta_1_2_D_5 :
    Record.Seeded (model (1 / 2) 5).spectrum 6 70272015e-7 (15 / 8) 6
      1719116e-8 53322902e-9 :=
  RPRing.seeded (model (1 / 2) 5) _ Chains.SpinOneXXZLargeD.Delta_1_2_D_5_valid

/-- Spin-1 XXZ-D chain, `Δ = 1/2`, `D = 9/2`. -/
theorem Delta_1_2_D_9_2 :
    Record.Seeded (model (1 / 2) (9 / 2)).spectrum 6 3837026e-6 2 6
      29487639e-9 88244325e-9 :=
  RPRing.seeded (model (1 / 2) (9 / 2)) _ Chains.SpinOneXXZLargeD.Delta_1_2_D_9_2_valid

/-- Spin-1 XXZ-D chain, `Δ = 1/2`, `D = 4`. -/
theorem Delta_1_2_D_4 :
    Record.Seeded (model (1 / 2) 4).spectrum 6 19243413e-7 (19 / 8) 6
      5635585e-8 13660277e-8 :=
  RPRing.seeded (model (1 / 2) 4) _ Chains.SpinOneXXZLargeD.Delta_1_2_D_4_valid

/-- Spin-1 XXZ-D chain, `Δ = 2`, `D = 6`. -/
theorem Delta_2_D_6 :
    Record.Seeded (model 2 6).spectrum 6 11077541e-6 (3 / 2) 6
      92052889e-10 36253215e-9 :=
  RPRing.seeded (model 2 6) _ Chains.SpinOneXXZLargeD.Delta_2_D_6_valid

/-- Spin-1 XXZ-D chain, `Δ = 2`, `D = 5`. -/
theorem Delta_2_D_5 :
    Record.Seeded (model 2 5).spectrum 6 42614919e-7 (7 / 4) 6
      26797388e-9 81331086e-9 :=
  RPRing.seeded (model 2 5) _ Chains.SpinOneXXZLargeD.Delta_2_D_5_valid

/-- Spin-1 XXZ-D chain, `Δ = 2`, `D = 9/2`. -/
theorem Delta_2_D_9_2 :
    Record.Seeded (model 2 (9 / 2)).spectrum 6 22286466e-7 2 6
      50211405e-9 12618261e-8 :=
  RPRing.seeded (model 2 (9 / 2)) _ Chains.SpinOneXXZLargeD.Delta_2_D_9_2_valid

/-- Spin-1 XXZ-D chain, `Δ = 2`, `D = 17/4`. -/
theorem Delta_2_D_17_4 :
    Record.Seeded (model 2 (17 / 4)).spectrum 6 12608614e-7 (9 / 4) 6
      72407887e-9 16105597e-8 :=
  RPRing.seeded (model 2 (17 / 4)) _ Chains.SpinOneXXZLargeD.Delta_2_D_17_4_valid

/-- Spin-1 XXZ-D chain, `Δ = 3`, `D = 7`. -/
theorem Delta_3_D_7 :
    Record.Seeded (model 3 7).spectrum 6 21923979e-6 (11 / 8) 6
      50757726e-10 18862934e-9 :=
  RPRing.seeded (model 3 7) _ Chains.SpinOneXXZLargeD.Delta_3_D_7_valid

/-- Spin-1 XXZ-D chain, `Δ = 3`, `D = 6`. -/
theorem Delta_3_D_6 :
    Record.Seeded (model 3 6).spectrum 6 87962163e-7 (3 / 2) 6
      1310657e-8 44038812e-9 :=
  RPRing.seeded (model 3 6) _ Chains.SpinOneXXZLargeD.Delta_3_D_6_valid

/-- Spin-1 XXZ-D chain, `Δ = 3`, `D = 5`. -/
theorem Delta_3_D_5 :
    Record.Seeded (model 3 5).spectrum 6 27737103e-7 (7 / 4) 6
      41470746e-9 11031898e-8 :=
  RPRing.seeded (model 3 5) _ Chains.SpinOneXXZLargeD.Delta_3_D_5_valid

/-- Spin-1 XXZ-D chain, `Δ = 3`, `D = 19/4`. -/
theorem Delta_3_D_19_4 :
    Record.Seeded (model 3 (19 / 4)).spectrum 6 18026524e-7 (15 / 8) 6
      58196248e-9 14156026e-8 :=
  RPRing.seeded (model 3 (19 / 4)) _ Chains.SpinOneXXZLargeD.Delta_3_D_19_4_valid

end Leaderboard.Records.SpinOneXXZLargeD
