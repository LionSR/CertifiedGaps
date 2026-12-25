/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.SpinOneBLBQLargeD
public import Leaderboard.Models.SpinOneBLBQLargeD

/-!
# Records: the spin-1 bilinear–biquadratic chain with single-ion anisotropy (Cartesian basis)

Every theorem below applies directly to `(model lam D).spectrum`, which is the exact unrotated
Cartesian-basis spectrum of `H_L = ∑ⱼ [Sⱼ·Sⱼ₊₁ - λ (Sⱼ·Sⱼ₊₁)²] + D ∑ⱼ (Sⱼᶻ)²` on `L` sites
(see `Leaderboard.Models.SpinOneBLBQLargeD.oc_eq` and `bondMatrix_eq`).
-/

@[expose] public section

namespace Leaderboard.Records.SpinOneBLBQLargeD

open CertifiedGaps Leaderboard.Models.SpinOneBLBQLargeD

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/4`, `D = 6`. -/
theorem lam_1_4_D_6 :
    Record.Seeded (model (1 / 4) 6).spectrum 6 11818775e-6 (11 / 8) 6 986628e-8 3359695e-8 :=
  RPRing.seeded (model (1 / 4) 6) _ Chains.SpinOneBLBQLargeD.lam_1_4_D_6_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/4`, `D = 5`. -/
theorem lam_1_4_D_5 :
    Record.Seeded (model (1 / 4) 5).spectrum 6 50458609e-7 (25 / 16) 6 2450091e-8 7017457e-8 :=
  RPRing.seeded (model (1 / 4) 5) _ Chains.SpinOneBLBQLargeD.lam_1_4_D_5_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/4`, `D = 9/2`. -/
theorem lam_1_4_D_9_2 :
    Record.Seeded (model (1 / 4) (9 / 2)).spectrum 6 29262321e-7 (27 / 16) 6
      4037471e-8 10599676e-8 :=
  RPRing.seeded (model (1 / 4) (9 / 2)) _ Chains.SpinOneBLBQLargeD.lam_1_4_D_9_2_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/4`, `D = 4`. -/
theorem lam_1_4_D_4 :
    Record.Seeded (model (1 / 4) 4).spectrum 6 12685122e-7 (31 / 16) 6 7114337e-8 16145738e-8 :=
  RPRing.seeded (model (1 / 4) 4) _ Chains.SpinOneBLBQLargeD.lam_1_4_D_4_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/2`, `D = 6`. -/
theorem lam_1_2_D_6 :
    Record.Seeded (model (1 / 2) 6).spectrum 6 89208155e-7 (19 / 16) 6 1288709e-8 4350344e-8 :=
  RPRing.seeded (model (1 / 2) 6) _ Chains.SpinOneBLBQLargeD.lam_1_2_D_6_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/2`, `D = 5`. -/
theorem lam_1_2_D_5 :
    Record.Seeded (model (1 / 2) 5).spectrum 6 39793396e-7 (21 / 16) 6 2926395e-8 854408e-7 :=
  RPRing.seeded (model (1 / 2) 5) _ Chains.SpinOneBLBQLargeD.lam_1_2_D_5_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/2`, `D = 9/2`. -/
theorem lam_1_2_D_9_2 :
    Record.Seeded (model (1 / 2) (9 / 2)).spectrum 6 24416297e-7 (23 / 16) 6
      4672367e-8 11943048e-8 :=
  RPRing.seeded (model (1 / 2) (9 / 2)) _ Chains.SpinOneBLBQLargeD.lam_1_2_D_9_2_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1/2`, `D = 17/4`. -/
theorem lam_1_2_D_17_4 :
    Record.Seeded (model (1 / 2) (17 / 4)).spectrum 6 17360131e-7 (3 / 2) 6
      59241e-6 14434734e-8 :=
  RPRing.seeded (model (1 / 2) (17 / 4)) _ Chains.SpinOneBLBQLargeD.lam_1_2_D_17_4_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1`, `D = 7`. -/
theorem lam_1_D_7 :
    Record.Seeded (model 1 7).spectrum 6 10082491e-6 (7 / 8) 6 1079736e-8 3921967e-8 :=
  RPRing.seeded (model 1 7) _ Chains.SpinOneBLBQLargeD.lam_1_D_7_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1`, `D = 6`. -/
theorem lam_1_D_6 :
    Record.Seeded (model 1 6).spectrum 6 55458983e-7 (15 / 16) 6 2065492e-8 6575093e-8 :=
  RPRing.seeded (model 1 6) _ Chains.SpinOneBLBQLargeD.lam_1_D_6_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1`, `D = 5`. -/
theorem lam_1_D_5 :
    Record.Seeded (model 1 5).spectrum 6 2717222e-6 (17 / 16) 6 4345956e-8 11116138e-8 :=
  RPRing.seeded (model 1 5) _ Chains.SpinOneBLBQLargeD.lam_1_D_5_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 1`, `D = 9/2`. -/
theorem lam_1_D_9_2 :
    Record.Seeded (model 1 (9 / 2)).spectrum 6 15278666e-7 (9 / 8) 6 6388699e-8 15254363e-8 :=
  RPRing.seeded (model 1 (9 / 2)) _ Chains.SpinOneBLBQLargeD.lam_1_D_9_2_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 2`, `D = 8`. -/
theorem lam_2_D_8 :
    Record.Seeded (model 2 8).spectrum 6 74758692e-7 (5 / 8) 6 1646099e-8 5037345e-8 :=
  RPRing.seeded (model 2 8) _ Chains.SpinOneBLBQLargeD.lam_2_D_8_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 2`, `D = 7`. -/
theorem lam_2_D_7 :
    Record.Seeded (model 2 7).spectrum 6 41756316e-7 (5 / 8) 6 2620221e-8 8317636e-8 :=
  RPRing.seeded (model 2 7) _ Chains.SpinOneBLBQLargeD.lam_2_D_7_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 2`, `D = 6`. -/
theorem lam_2_D_6 :
    Record.Seeded (model 2 6).spectrum 6 23870445e-7 (11 / 16) 6 4673243e-8 12156136e-8 :=
  RPRing.seeded (model 2 6) _ Chains.SpinOneBLBQLargeD.lam_2_D_6_valid

/-- The spin-1 BLBQ chain with single-ion anisotropy, `λ = 2`, `D = 11/2`. -/
theorem lam_2_D_11_2 :
    Record.Seeded (model 2 (11 / 2)).spectrum 6 15608506e-7 (3 / 4) 6 6539201e-8 14994272e-8 :=
  RPRing.seeded (model 2 (11 / 2)) _ Chains.SpinOneBLBQLargeD.lam_2_D_11_2_valid

end Leaderboard.Records.SpinOneBLBQLargeD
