/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.RPRing
import Leaderboard.Chains.KondoNecklace
import Leaderboard.Models.KondoNecklace

/-! # Records: the Kondo necklace (physical frame) -/

namespace Leaderboard.Records.KondoNecklace

open CertifiedGaps Leaderboard.Models.KondoNecklace

/-- The Kondo necklace, `D = 0`, `J = 4`. -/
theorem D_0_J_4 :
    Record.Seeded (physicalSpectrum 0 4) 4 1316168e-4 (5 / 2) 4 15211136e-10 28620935e-10 :=
  RPRing.seeded (model 0 4) _ Chains.KondoNecklace.D_0_J_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 3`. -/
theorem D_0_J_3 :
    Record.Seeded (physicalSpectrum 0 3) 4 43517437e-6 3 4 43311878e-10 87070931e-10 :=
  RPRing.seeded (model 0 3) _ Chains.KondoNecklace.D_0_J_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 2`. -/
theorem D_0_J_2 :
    Record.Seeded (physicalSpectrum 0 2) 4 13953186e-6 (17 / 4) 4 20139155e-9 20186926e-9 :=
  RPRing.seeded (model 0 2) _ Chains.KondoNecklace.D_0_J_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 3/2`. -/
theorem D_0_J_3_2 :
    Record.Seeded (physicalSpectrum 0 (3 / 2)) 4 56439721e-7 (23 / 4) 4 60154638e-9 29036231e-9 :=
  RPRing.seeded (model 0 (3 / 2)) _ Chains.KondoNecklace.D_0_J_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 5/4`. -/
theorem D_0_J_5_4 :
    Record.Seeded (physicalSpectrum 0 (5 / 4)) 8 38053242e-6 (21 / 2) 8 4969144e-9 99135946e-10 :=
  RPRing.seeded (model 0 (5 / 4)) _ Chains.KondoNecklace.D_0_J_5_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 1`. -/
theorem D_0_J_1 :
    Record.Seeded (physicalSpectrum 0 1) 8 85978539e-7 13 8 20646551e-9 40866821e-9 :=
  RPRing.seeded (model 0 1) _ Chains.KondoNecklace.D_0_J_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 9/10`. -/
theorem D_0_J_9_10 :
    Record.Seeded (physicalSpectrum 0 (9 / 10)) 8 40840493e-7 (59 / 4) 8 39510109e-9 77459168e-9 :=
  RPRing.seeded (model 0 (9 / 10)) _ Chains.KondoNecklace.D_0_J_9_10_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 0`, `J = 4/5`. -/
theorem D_0_J_4_5 :
    Record.Seeded (physicalSpectrum 0 (4 / 5)) 8 1324891e-6 (73 / 4) 8 79846998e-9 15331846e-8 :=
  RPRing.seeded (model 0 (4 / 5)) _ Chains.KondoNecklace.D_0_J_4_5_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 4`. -/
theorem D_1_J_4 :
    Record.Seeded (physicalSpectrum 1 4) 4 96627703e-6 (5 / 2) 4 26150861e-10 34559586e-10 :=
  RPRing.seeded (model 1 4) _ Chains.KondoNecklace.D_1_J_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 3`. -/
theorem D_1_J_3 :
    Record.Seeded (physicalSpectrum 1 3) 4 29911261e-6 3 4 77378959e-10 11460889e-9 :=
  RPRing.seeded (model 1 3) _ Chains.KondoNecklace.D_1_J_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 2`. -/
theorem D_1_J_2 :
    Record.Seeded (physicalSpectrum 1 2) 4 85476644e-7 (9 / 2) 4 39665161e-9 22658446e-9 :=
  RPRing.seeded (model 1 2) _ Chains.KondoNecklace.D_1_J_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 3/2`. -/
theorem D_1_J_3_2 :
    Record.Seeded (physicalSpectrum 1 (3 / 2)) 8 54124635e-6 (19 / 2) 8 35122555e-10 70121739e-10 :=
  RPRing.seeded (model 1 (3 / 2)) _ Chains.KondoNecklace.D_1_J_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 5/4`. -/
theorem D_1_J_5_4 :
    Record.Seeded (physicalSpectrum 1 (5 / 4)) 8 15131474e-6 (45 / 4) 8 12157348e-9 24166894e-9 :=
  RPRing.seeded (model 1 (5 / 4)) _ Chains.KondoNecklace.D_1_J_5_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 11/10`. -/
theorem D_1_J_11_10 :
    Record.Seeded (physicalSpectrum 1 (11 / 10)) 8 62374412e-7 13 8 27562626e-9 54365553e-9 :=
  RPRing.seeded (model 1 (11 / 10)) _ Chains.KondoNecklace.D_1_J_11_10_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The Kondo necklace, `D = 1`, `J = 1`. -/
theorem D_1_J_1 :
    Record.Seeded (physicalSpectrum 1 1) 8 31029456e-7 15 8 48974354e-9 95550219e-9 :=
  RPRing.seeded (model 1 1) _ Chains.KondoNecklace.D_1_J_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

end Leaderboard.Records.KondoNecklace
