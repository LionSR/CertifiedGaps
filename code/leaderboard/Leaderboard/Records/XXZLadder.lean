/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.XXZLadder
public import Leaderboard.Models.XXZLadder

/-! # Records: the two-leg spin-1/2 XXZ ladder (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.XXZLadder

open CertifiedGaps Leaderboard.Models.XXZLadder

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 0`, `J⊥ = 8`. -/
theorem Delta_0_Jperp_8 :
    Record.Seeded (physicalSpectrum 0 8) 4 14776768e-6 2 4 18823501e-9 19372253e-9 :=
  RPRing.seeded (model 0 8) _ Chains.XXZLadder.Delta_0_Jperp_8_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 0`, `J⊥ = 6`. -/
theorem Delta_0_Jperp_6 :
    Record.Seeded (physicalSpectrum 0 6) 4 55913724e-7 (5 / 2) 4 52469735e-9 39761137e-9 :=
  RPRing.seeded (model 0 6) _ Chains.XXZLadder.Delta_0_Jperp_6_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 0`, `J⊥ = 5`. -/
theorem Delta_0_Jperp_5 :
    Record.Seeded (physicalSpectrum 0 5) 4 29577496e-7 3 4 9968109e-8 50994676e-9 :=
  RPRing.seeded (model 0 5) _ Chains.XXZLadder.Delta_0_Jperp_5_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 0`, `J⊥ = 17/4`. -/
theorem Delta_0_Jperp_17_4 :
    Record.Seeded (physicalSpectrum 0 (17 / 4)) 4 13443738e-7 (15 / 4) 4 17690711e-8 49257614e-9 :=
  RPRing.seeded (model 0 (17 / 4)) _ Chains.XXZLadder.Delta_0_Jperp_17_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 1/2`, `J⊥ = 5`. -/
theorem Delta_1_2_Jperp_5 :
    Record.Seeded (physicalSpectrum (1 / 2) 5) 4 11465685e-6 (17 / 8) 4 27527246e-9 20650742e-9 :=
  RPRing.seeded (model (1 / 2) 5) _ Chains.XXZLadder.Delta_1_2_Jperp_5_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 1/2`, `J⊥ = 4`. -/
theorem Delta_1_2_Jperp_4 :
    Record.Seeded (physicalSpectrum (1 / 2) 4) 4 50901967e-7 (5 / 2) 4 61248386e-9 37715689e-9 :=
  RPRing.seeded (model (1 / 2) 4) _ Chains.XXZLadder.Delta_1_2_Jperp_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 1/2`, `J⊥ = 7/2`. -/
theorem Delta_1_2_Jperp_7_2 :
    Record.Seeded (physicalSpectrum (1 / 2) (7 / 2)) 4 31443462e-7 (23 / 8) 4
      99764312e-9 42402337e-9 :=
  RPRing.seeded (model (1 / 2) (7 / 2)) _ Chains.XXZLadder.Delta_1_2_Jperp_7_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 1/2`, `J⊥ = 3`. -/
theorem Delta_1_2_Jperp_3 :
    Record.Seeded (physicalSpectrum (1 / 2) 3) 4 14766737e-7 (27 / 8) 4 16889463e-8 50311937e-9 :=
  RPRing.seeded (model (1 / 2) 3) _ Chains.XXZLadder.Delta_1_2_Jperp_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 2`, `J⊥ = 6`. -/
theorem Delta_2_Jperp_6 :
    Record.Seeded (physicalSpectrum 2 6) 4 99893665e-7 (5 / 4) 4 31379998e-9 23374881e-9 :=
  RPRing.seeded (model 2 6) _ Chains.XXZLadder.Delta_2_Jperp_6_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 2`, `J⊥ = 5`. -/
theorem Delta_2_Jperp_5 :
    Record.Seeded (physicalSpectrum 2 5) 4 46742454e-7 (11 / 8) 4 58770012e-9 48940929e-9 :=
  RPRing.seeded (model 2 5) _ Chains.XXZLadder.Delta_2_Jperp_5_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 2`, `J⊥ = 4`. -/
theorem Delta_2_Jperp_4 :
    Record.Seeded (physicalSpectrum 2 4) 4 20480799e-7 (15 / 8) 4 13718514e-8 51190896e-9 :=
  RPRing.seeded (model 2 4) _ Chains.XXZLadder.Delta_2_Jperp_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 2`, `J⊥ = 15/4`. -/
theorem Delta_2_Jperp_15_4 :
    Record.Seeded (physicalSpectrum 2 (15 / 4)) 4 13541808e-7 2 4 16925143e-8 60230824e-9 :=
  RPRing.seeded (model 2 (15 / 4)) _ Chains.XXZLadder.Delta_2_Jperp_15_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 3`, `J⊥ = 8`. -/
theorem Delta_3_Jperp_8 :
    Record.Seeded (physicalSpectrum 3 8) 4 60693125e-7 (7 / 8) 4 44149924e-9 42238391e-9 :=
  RPRing.seeded (model 3 8) _ Chains.XXZLadder.Delta_3_Jperp_8_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 3`, `J⊥ = 7`. -/
theorem Delta_3_Jperp_7 :
    Record.Seeded (physicalSpectrum 3 7) 4 38264711e-7 1 4 72361206e-9 53967265e-9 :=
  RPRing.seeded (model 3 7) _ Chains.XXZLadder.Delta_3_Jperp_7_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 3`, `J⊥ = 6`. -/
theorem Delta_3_Jperp_6 :
    Record.Seeded (physicalSpectrum 3 6) 4 21083423e-7 (5 / 4) 4 1300486e-7 57274502e-9 :=
  RPRing.seeded (model 3 6) _ Chains.XXZLadder.Delta_3_Jperp_6_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The two-leg spin-1/2 XXZ ladder, `Δ = 3`, `J⊥ = 11/2`. -/
theorem Delta_3_Jperp_11_2 :
    Record.Seeded (physicalSpectrum 3 (11 / 2)) 4 11743856e-7 (3 / 2) 4 18455028e-8 50352593e-9 :=
  RPRing.seeded (model 3 (11 / 2)) _ Chains.XXZLadder.Delta_3_Jperp_11_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

end Leaderboard.Records.XXZLadder
