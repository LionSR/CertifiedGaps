/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.Record
public import Leaderboard.RPRing
public import Leaderboard.Models.SpinOneDimerizedXXZ
public import Leaderboard.Chains.SpinOneDimerizedXXZ

/-!
# Leaderboard records: dimerized spin-1 XXZ chain

Seeded uniform spectral gap records for the periodic dimerized spin-1 XXZ chain
`Leaderboard.Models.SpinOneDimerizedXXZ.model Δ δ` (`Δ ≥ 0`, `δ ∈ (0, 1)`) in the
physical Cartesian basis, covering every even ring length `L ≥ 2` cells (`2L` spins).
-/

@[expose] public section

namespace Leaderboard.Records.SpinOneDimerizedXXZ

open CertifiedGaps Leaderboard.Models.SpinOneDimerizedXXZ
open Leaderboard.Chains.SpinOneDimerizedXXZ

/-- Dimerized spin-1 XXZ chain, `Δ = 0`, `δ = 19/20`. -/
theorem D_0_d_19_20 :
    Record.Seeded (model 0 (19 / 20)).spectrum 2 64318367e-7 (31 / 4) 2
      49147277e-9 31897254e-9 :=
  RPRing.seeded (model 0 (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_0_d_19_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 0`, `δ = 9/10`. -/
theorem D_0_d_9_10 :
    Record.Seeded (model 0 (9 / 10)).spectrum 2 13041592e-7 (15 / 2) 2
      17677265e-8 52825091e-9 :=
  RPRing.seeded (model 0 (9 / 10)) _
    Chains.SpinOneDimerizedXXZ.D_0_d_9_10_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 1/2`, `δ = 19/20`. -/
theorem D_1_2_d_19_20 :
    Record.Seeded (model (1 / 2) (19 / 20)).spectrum 2 14205223e-6 5 2
      19407569e-9 20245885e-9 :=
  RPRing.seeded (model (1 / 2) (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_1_2_d_19_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 1/2`, `δ = 9/10`. -/
theorem D_1_2_d_9_10 :
    Record.Seeded (model (1 / 2) (9 / 10)).spectrum 2 41187743e-7 (9 / 2) 2
      70537266e-9 48082352e-9 :=
  RPRing.seeded (model (1 / 2) (9 / 10)) _
    Chains.SpinOneDimerizedXXZ.D_1_2_d_9_10_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 1/2`, `δ = 17/20`. -/
theorem D_1_2_d_17_20 :
    Record.Seeded (model (1 / 2) (17 / 20)).spectrum 2 16419913e-7 (19 / 4) 2
      16207756e-8 46257103e-9 :=
  RPRing.seeded (model (1 / 2) (17 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_1_2_d_17_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 3/2`, `δ = 19/20`. -/
theorem D_3_2_d_19_20 :
    Record.Seeded (model (3 / 2) (19 / 20)).spectrum 2 15371191e-6 (15 / 4) 2
      19574659e-9 17136266e-9 :=
  RPRing.seeded (model (3 / 2) (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_3_2_d_19_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 3/2`, `δ = 9/10`. -/
theorem D_3_2_d_9_10 :
    Record.Seeded (model (3 / 2) (9 / 10)).spectrum 2 41570192e-7 (13 / 4) 2
      6895552e-8 49002496e-9 :=
  RPRing.seeded (model (3 / 2) (9 / 10)) _
    Chains.SpinOneDimerizedXXZ.D_3_2_d_9_10_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 3/2`, `δ = 17/20`. -/
theorem D_3_2_d_17_20 :
    Record.Seeded (model (3 / 2) (17 / 20)).spectrum 2 16279815e-7 (13 / 4) 2
      15137597e-8 63657273e-9 :=
  RPRing.seeded (model (3 / 2) (17 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_3_2_d_17_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 2`, `δ = 19/20`. -/
theorem D_2_d_19_20 :
    Record.Seeded (model 2 (19 / 20)).spectrum 2 79531026e-7 4 2
      39074553e-9 28313684e-9 :=
  RPRing.seeded (model 2 (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_2_d_19_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 2`, `δ = 9/10`. -/
theorem D_2_d_9_10 :
    Record.Seeded (model 2 (9 / 10)).spectrum 2 19274677e-7 (15 / 4) 2
      1402492e-7 55819282e-9 :=
  RPRing.seeded (model 2 (9 / 10)) _
    Chains.SpinOneDimerizedXXZ.D_2_d_9_10_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 5/2`, `δ = 19/20`. -/
theorem D_5_2_d_19_20 :
    Record.Seeded (model (5 / 2) (19 / 20)).spectrum 2 39703485e-7 (17 / 4) 2
      75309819e-9 46206595e-9 :=
  RPRing.seeded (model (5 / 2) (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_5_2_d_19_20_valid

/-- Dimerized spin-1 XXZ chain, `Δ = 3`, `δ = 19/20`. -/
theorem D_3_d_19_20 :
    Record.Seeded (model 3 (19 / 20)).spectrum 2 19718177e-7 (19 / 4) 2
      13681403e-8 574553e-7 :=
  RPRing.seeded (model 3 (19 / 20)) _
    Chains.SpinOneDimerizedXXZ.D_3_d_19_20_valid

end Leaderboard.Records.SpinOneDimerizedXXZ
