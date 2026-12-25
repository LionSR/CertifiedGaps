/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.DimerizedXXZ
public import Leaderboard.Models.DimerizedXXZ

/-! # Records: the dimerized spin-1/2 XXZ chain (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.DimerizedXXZ

open CertifiedGaps Leaderboard.Models.DimerizedXXZ

/-- The dimerized spin-1/2 XXZ chain, `Δ = 1/2`, `δ = 4/5`. -/
theorem Delta_1_2_delta_4_5 :
    Record.Seeded (physicalSpectrum (1 / 2) (4 / 5))
      4 90734175e-5 (17 / 2) 4 24335753e-11 40115684e-11 :=
  RPRing.seeded (model (1 / 2) (4 / 5)) _ Chains.DimerizedXXZ.Delta_1_2_delta_4_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 1/2`, `δ = 3/5`. -/
theorem Delta_1_2_delta_3_5 :
    Record.Seeded (physicalSpectrum (1 / 2) (3 / 5))
      4 4628933e-5 (15 / 2) 4 56695036e-10 69249394e-10 :=
  RPRing.seeded (model (1 / 2) (3 / 5)) _ Chains.DimerizedXXZ.Delta_1_2_delta_3_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 1/2`, `δ = 1/2`. -/
theorem Delta_1_2_delta_1_2 :
    Record.Seeded (physicalSpectrum (1 / 2) (1 / 2))
      4 16431871e-6 (15 / 2) 4 18261948e-9 16195678e-9 :=
  RPRing.seeded (model (1 / 2) (1 / 2)) _ Chains.DimerizedXXZ.Delta_1_2_delta_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 1/2`, `δ = 2/5`. -/
theorem Delta_1_2_delta_2_5 :
    Record.Seeded (physicalSpectrum (1 / 2) (2 / 5))
      4 61089108e-7 (31 / 4) 4 52038239e-9 3259667e-8 :=
  RPRing.seeded (model (1 / 2) (2 / 5)) _ Chains.DimerizedXXZ.Delta_1_2_delta_2_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 1/2`, `δ = 3/10`. -/
theorem Delta_1_2_delta_3_10 :
    Record.Seeded (physicalSpectrum (1 / 2) (3 / 10))
      4 19881074e-7 (17 / 2) 4 13826122e-8 54109531e-9 :=
  RPRing.seeded (model (1 / 2) (3 / 10)) _ Chains.DimerizedXXZ.Delta_1_2_delta_3_10_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 2`, `δ = 4/5`. -/
theorem Delta_2_delta_4_5 :
    Record.Seeded (physicalSpectrum 2 (4 / 5))
      4 4774156e-4 (23 / 4) 4 54629789e-11 69129309e-11 :=
  RPRing.seeded (model 2 (4 / 5)) _ Chains.DimerizedXXZ.Delta_2_delta_4_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 2`, `δ = 3/5`. -/
theorem Delta_2_delta_3_5 :
    Record.Seeded (physicalSpectrum 2 (3 / 5))
      4 23968854e-6 5 4 11937923e-9 12061723e-9 :=
  RPRing.seeded (model 2 (3 / 5)) _ Chains.DimerizedXXZ.Delta_2_delta_3_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 2`, `δ = 1/2`. -/
theorem Delta_2_delta_1_2 :
    Record.Seeded (physicalSpectrum 2 (1 / 2))
      4 82606632e-7 5 4 36765996e-9 28518918e-9 :=
  RPRing.seeded (model 2 (1 / 2)) _ Chains.DimerizedXXZ.Delta_2_delta_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 2`, `δ = 2/5`. -/
theorem Delta_2_delta_2_5 :
    Record.Seeded (physicalSpectrum 2 (2 / 5))
      4 29003173e-7 (21 / 4) 4 98270816e-9 55538695e-9 :=
  RPRing.seeded (model 2 (2 / 5)) _ Chains.DimerizedXXZ.Delta_2_delta_2_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 3`, `δ = 4/5`. -/
theorem Delta_3_delta_4_5 :
    Record.Seeded (physicalSpectrum 3 (4 / 5))
      4 10930751e-5 5 4 22597067e-10 31049196e-10 :=
  RPRing.seeded (model 3 (4 / 5)) _ Chains.DimerizedXXZ.Delta_3_delta_4_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 3`, `δ = 3/5`. -/
theorem Delta_3_delta_3_5 :
    Record.Seeded (physicalSpectrum 3 (3 / 5))
      4 60497552e-7 (9 / 2) 4 47142714e-9 392583e-7 :=
  RPRing.seeded (model 3 (3 / 5)) _ Chains.DimerizedXXZ.Delta_3_delta_3_5_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

/-- The dimerized spin-1/2 XXZ chain, `Δ = 3`, `δ = 1/2`. -/
theorem Delta_3_delta_1_2 :
    Record.Seeded (physicalSpectrum 3 (1 / 2))
      4 19003342e-7 (21 / 4) 4 14342217e-8 53230378e-9 :=
  RPRing.seeded (model 3 (1 / 2)) _ Chains.DimerizedXXZ.Delta_3_delta_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by omega)).symm

end Leaderboard.Records.DimerizedXXZ
