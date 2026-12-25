/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.SpinOneBLBQDimerized
public import Leaderboard.Models.SpinOneBLBQDimerized

/-! # Records: the dimerized spin-one BLBQ chain (two-spin cells) -/

@[expose] public section

namespace Leaderboard.Records.SpinOneBLBQDimerized

open CertifiedGaps Leaderboard.Models.SpinOneBLBQDimerized

/-- The dimerized spin-one BLBQ chain, `lam = 1/4`, `δ = 9/10`. -/
theorem lam_1_4_d_9_10 :
    Record.Seeded (model (1 / 4) (9 / 10)).spectrum
      2 12976015e-6 (17 / 8) 2 22384233e-9 2076837e-8 :=
  RPRing.seeded (model (1 / 4) (9 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_1_4_d_9_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/4`, `δ = 4/5`. -/
theorem lam_1_4_d_4_5 :
    Record.Seeded (model (1 / 4) (4 / 5)).spectrum
      2 34127222e-7 2 2 88697402e-9 46952907e-9 :=
  RPRing.seeded (model (1 / 4) (4 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_1_4_d_4_5_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/4`, `δ = 3/4`. -/
theorem lam_1_4_d_3_4 :
    Record.Seeded (model (1 / 4) (3 / 4)).spectrum
      2 19376533e-7 (33 / 16) 2 14422073e-8 49046346e-9 :=
  RPRing.seeded (model (1 / 4) (3 / 4)) _
    Chains.SpinOneBLBQDimerized.lam_1_4_d_3_4_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/2`, `δ = 9/10`. -/
theorem lam_1_2_d_9_10 :
    Record.Seeded (model (1 / 2) (9 / 10)).spectrum
      2 19529805e-6 (25 / 16) 2 14703232e-9 14543194e-9 :=
  RPRing.seeded (model (1 / 2) (9 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_1_2_d_9_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/2`, `δ = 4/5`. -/
theorem lam_1_2_d_4_5 :
    Record.Seeded (model (1 / 2) (4 / 5)).spectrum
      2 52275726e-7 (23 / 16) 2 58182286e-9 39001828e-9 :=
  RPRing.seeded (model (1 / 2) (4 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_1_2_d_4_5_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/2`, `δ = 3/4`. -/
theorem lam_1_2_d_3_4 :
    Record.Seeded (model (1 / 2) (3 / 4)).spectrum
      2 32155353e-7 (23 / 16) 2 93523032e-9 48156157e-9 :=
  RPRing.seeded (model (1 / 2) (3 / 4)) _
    Chains.SpinOneBLBQDimerized.lam_1_2_d_3_4_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1/2`, `δ = 7/10`. -/
theorem lam_1_2_d_7_10 :
    Record.Seeded (model (1 / 2) (7 / 10)).spectrum
      2 19858922e-7 (3 / 2) 2 14321372e-8 4676667e-8 :=
  RPRing.seeded (model (1 / 2) (7 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_1_2_d_7_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1`, `δ = 9/10`. -/
theorem lam_1_d_9_10 :
    Record.Seeded (model 1 (9 / 10)).spectrum
      2 3283921e-5 (17 / 16) 2 9821983e-9 77478344e-10 :=
  RPRing.seeded (model 1 (9 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_1_d_9_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1`, `δ = 4/5`. -/
theorem lam_1_d_4_5 :
    Record.Seeded (model 1 (4 / 5)).spectrum
      2 78663922e-7 (15 / 16) 2 37964374e-9 30351992e-9 :=
  RPRing.seeded (model 1 (4 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_1_d_4_5_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1`, `δ = 7/10`. -/
theorem lam_1_d_7_10 :
    Record.Seeded (model 1 (7 / 10)).spectrum
      2 32829154e-7 (15 / 16) 2 92627829e-9 46638839e-9 :=
  RPRing.seeded (model 1 (7 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_1_d_7_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 1`, `δ = 3/5`. -/
theorem lam_1_d_3_5 :
    Record.Seeded (model 1 (3 / 5)).spectrum
      2 11098762e-7 1 2 18703786e-8 50286261e-9 :=
  RPRing.seeded (model 1 (3 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_1_d_3_5_valid

/-- The dimerized spin-one BLBQ chain, `lam = 2`, `δ = 9/10`. -/
theorem lam_2_d_9_10 :
    Record.Seeded (model 2 (9 / 10)).spectrum
      2 42198145e-6 (5 / 8) 2 69780472e-10 68304749e-10 :=
  RPRing.seeded (model 2 (9 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_2_d_9_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 2`, `δ = 4/5`. -/
theorem lam_2_d_4_5 :
    Record.Seeded (model 2 (4 / 5)).spectrum
      2 10489544e-6 (9 / 16) 2 27837277e-9 24784012e-9 :=
  RPRing.seeded (model 2 (4 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_2_d_4_5_valid

/-- The dimerized spin-one BLBQ chain, `lam = 2`, `δ = 7/10`. -/
theorem lam_2_d_7_10 :
    Record.Seeded (model 2 (7 / 10)).spectrum
      2 45578753e-7 (9 / 16) 2 69264268e-9 38690139e-9 :=
  RPRing.seeded (model 2 (7 / 10)) _
    Chains.SpinOneBLBQDimerized.lam_2_d_7_10_valid

/-- The dimerized spin-one BLBQ chain, `lam = 2`, `δ = 3/5`. -/
theorem lam_2_d_3_5 :
    Record.Seeded (model 2 (3 / 5)).spectrum
      2 19423979e-7 (9 / 16) 2 13549871e-8 61527784e-9 :=
  RPRing.seeded (model 2 (3 / 5)) _
    Chains.SpinOneBLBQDimerized.lam_2_d_3_5_valid

end Leaderboard.Records.SpinOneBLBQDimerized
