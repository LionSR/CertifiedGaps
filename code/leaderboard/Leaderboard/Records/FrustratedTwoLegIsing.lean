/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.FrustratedTwoLegIsing
public import Leaderboard.Models.FrustratedTwoLegIsing

/-! # Records: the frustrated two-leg transverse-field Ising ladder (rung cells) -/

@[expose] public section

namespace Leaderboard.Records.FrustratedTwoLegIsing

open CertifiedGaps Leaderboard.Models.FrustratedTwoLegIsing

/-- The frustrated two-leg TFIM ladder, `Jx = -1`, `g = 5`. -/
theorem Jx_m1_g_5 :
    Record.Seeded (model (-1) 5).spectrum 4 78185611e-7 (3 / 4) 4 36227293e-9 32683318e-9 :=
  RPRing.seeded (model (-1) 5) _ Chains.FrustratedTwoLegIsing.Jx_m1_g_5_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1`, `g = 4`. -/
theorem Jx_m1_g_4 :
    Record.Seeded (model (-1) 4).spectrum 4 38750457e-7 (15 / 16) 4 79388614e-9 43715656e-9 :=
  RPRing.seeded (model (-1) 4) _ Chains.FrustratedTwoLegIsing.Jx_m1_g_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1`, `g = 7/2`. -/
theorem Jx_m1_g_7_2 :
    Record.Seeded (model (-1) (7 / 2)).spectrum 4 23089687e-7 (9 / 8) 4 12978136e-8 43743908e-9 :=
  RPRing.seeded (model (-1) (7 / 2)) _ Chains.FrustratedTwoLegIsing.Jx_m1_g_7_2_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1`, `g = 13/4`. -/
theorem Jx_m1_g_13_4 :
    Record.Seeded (model (-1) (13 / 4)).spectrum 4 15132719e-7 (5 / 4) 4 16974363e-8 45659163e-9 :=
  RPRing.seeded (model (-1) (13 / 4)) _ Chains.FrustratedTwoLegIsing.Jx_m1_g_13_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/2`, `g = 4`. -/
theorem Jx_m1_2_g_4 :
    Record.Seeded (model (-1 / 2) 4).spectrum 4 11914397e-6 1 4 24433493e-9 22312698e-9 :=
  RPRing.seeded (model (-1 / 2) 4) _ Chains.FrustratedTwoLegIsing.Jx_m1_2_g_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/2`, `g = 3`. -/
theorem Jx_m1_2_g_3 :
    Record.Seeded (model (-1 / 2) 3).spectrum 4 51871328e-7 (21 / 16) 4 61466573e-9 35568728e-9 :=
  RPRing.seeded (model (-1 / 2) 3) _ Chains.FrustratedTwoLegIsing.Jx_m1_2_g_3_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/2`, `g = 5/2`. -/
theorem Jx_m1_2_g_5_2 :
    Record.Seeded (model (-1 / 2) (5 / 2)).spectrum
      4 27498975e-7 (25 / 16) 4 10738683e-8 50487675e-9 :=
  RPRing.seeded (model (-1 / 2) (5 / 2)) _ Chains.FrustratedTwoLegIsing.Jx_m1_2_g_5_2_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/2`, `g = 9/4`. -/
theorem Jx_m1_2_g_9_4 :
    Record.Seeded (model (-1 / 2) (9 / 4)).spectrum
      4 17870225e-7 (29 / 16) 4 15180543e-8 49738809e-9 :=
  RPRing.seeded (model (-1 / 2) (9 / 4)) _ Chains.FrustratedTwoLegIsing.Jx_m1_2_g_9_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/4`, `g = 4`. -/
theorem Jx_m1_4_g_4 :
    Record.Seeded (model (-1 / 4) 4).spectrum 4 15731272e-6 (17 / 16) 4 18214794e-9 1776008e-8 :=
  RPRing.seeded (model (-1 / 4) 4) _ Chains.FrustratedTwoLegIsing.Jx_m1_4_g_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/4`, `g = 3`. -/
theorem Jx_m1_4_g_3 :
    Record.Seeded (model (-1 / 4) 3).spectrum 4 56426403e-7 (11 / 8) 4 5280791e-8 38563136e-9 :=
  RPRing.seeded (model (-1 / 4) 3) _ Chains.FrustratedTwoLegIsing.Jx_m1_4_g_3_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/4`, `g = 5/2`. -/
theorem Jx_m1_4_g_5_2 :
    Record.Seeded (model (-1 / 4) (5 / 2)).spectrum
      4 26641574e-7 (7 / 4) 4 11116583e-8 49693811e-9 :=
  RPRing.seeded (model (-1 / 4) (5 / 2)) _ Chains.FrustratedTwoLegIsing.Jx_m1_4_g_5_2_valid

/-- The frustrated two-leg TFIM ladder, `Jx = -1/4`, `g = 9/4`. -/
theorem Jx_m1_4_g_9_4 :
    Record.Seeded (model (-1 / 4) (9 / 4)).spectrum
      4 13138196e-7 (17 / 8) 4 17696385e-8 51734813e-9 :=
  RPRing.seeded (model (-1 / 4) (9 / 4)) _ Chains.FrustratedTwoLegIsing.Jx_m1_4_g_9_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1/2`, `g = 5`. -/
theorem Jx_1_2_g_5 :
    Record.Seeded (model (1 / 2) 5).spectrum 4 59840862e-7 (13 / 16) 4 46530886e-9 40808911e-9 :=
  RPRing.seeded (model (1 / 2) 5) _ Chains.FrustratedTwoLegIsing.Jx_1_2_g_5_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1/2`, `g = 9/2`. -/
theorem Jx_1_2_g_9_2 :
    Record.Seeded (model (1 / 2) (9 / 2)).spectrum
      4 3793625e-6 (15 / 16) 4 78091113e-9 47924632e-9 :=
  RPRing.seeded (model (1 / 2) (9 / 2)) _ Chains.FrustratedTwoLegIsing.Jx_1_2_g_9_2_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1/2`, `g = 4`. -/
theorem Jx_1_2_g_4 :
    Record.Seeded (model (1 / 2) 4).spectrum 4 18939405e-7 (9 / 8) 4 13962592e-8 59308553e-9 :=
  RPRing.seeded (model (1 / 2) 4) _ Chains.FrustratedTwoLegIsing.Jx_1_2_g_4_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1`, `g = 6`. -/
theorem Jx_1_g_6 :
    Record.Seeded (model 1 6).spectrum 4 46089497e-7 (11 / 16) 4 65185329e-9 42763633e-9 :=
  RPRing.seeded (model 1 6) _ Chains.FrustratedTwoLegIsing.Jx_1_g_6_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1`, `g = 11/2`. -/
theorem Jx_1_g_11_2 :
    Record.Seeded (model 1 (11 / 2)).spectrum 4 28836246e-7 (3 / 4) 4 96913676e-9 58070208e-9 :=
  RPRing.seeded (model 1 (11 / 2)) _ Chains.FrustratedTwoLegIsing.Jx_1_g_11_2_valid

/-- The frustrated two-leg TFIM ladder, `Jx = 1`, `g = 5`. -/
theorem Jx_1_g_5 :
    Record.Seeded (model 1 5).spectrum 4 16076477e-7 (15 / 16) 4 16075382e-8 5139557e-8 :=
  RPRing.seeded (model 1 5) _ Chains.FrustratedTwoLegIsing.Jx_1_g_5_valid

end Leaderboard.Records.FrustratedTwoLegIsing
