/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.DimerizedHeisenbergStaggered
public import Leaderboard.Models.DimerizedHeisenbergStaggered

/-!
# Records: the dimerized spin-½ Heisenberg chain in a staggered field (physical frame, 2-spin cells)
-/

@[expose] public section

namespace Leaderboard.Records.DimerizedHeisenbergStaggered

open CertifiedGaps Leaderboard.Models.DimerizedHeisenbergStaggered

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/10`, `h = 1/2`. -/
theorem delta_1_10_h_1_2 :
    Record.Seeded (physicalSpectrum (1 / 10) (1 / 2)) 4 28118323e-6 (11 / 2) 4
      99871113e-10 10565636e-9 :=
  RPRing.seeded (model (1 / 10) (1 / 2)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_10_h_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/10`, `h = 1/4`. -/
theorem delta_1_10_h_1_4 :
    Record.Seeded (physicalSpectrum (1 / 10) (1 / 4)) 4 42752636e-7 (49 / 8) 4
      70200227e-9 44438864e-9 :=
  RPRing.seeded (model (1 / 10) (1 / 4)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_10_h_1_4_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/5`, `h = 1/2`. -/
theorem delta_1_5_h_1_2 :
    Record.Seeded (physicalSpectrum (1 / 5) (1 / 2)) 4 34060216e-6 (11 / 2) 4
      80248022e-10 90150293e-10 :=
  RPRing.seeded (model (1 / 5) (1 / 2)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_5_h_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/5`, `h = 1/4`. -/
theorem delta_1_5_h_1_4 :
    Record.Seeded (physicalSpectrum (1 / 5) (1 / 4)) 4 60876838e-7 6 4
      49731052e-9 35744682e-9 :=
  RPRing.seeded (model (1 / 5) (1 / 4)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_5_h_1_4_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/5`, `h = 3/20`. -/
theorem delta_1_5_h_3_20 :
    Record.Seeded (physicalSpectrum (1 / 5) (3 / 20)) 4 24787883e-7 (53 / 8) 4
      11618853e-8 53083129e-9 :=
  RPRing.seeded (model (1 / 5) (3 / 20)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_5_h_3_20_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/5`, `h = 1/10`. -/
theorem delta_1_5_h_1_10 :
    Record.Seeded (physicalSpectrum (1 / 5) (1 / 10)) 4 12721574e-7 (29 / 4) 4
      17754352e-8 54179396e-9 :=
  RPRing.seeded (model (1 / 5) (1 / 10)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_5_h_1_10_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 3/10`, `h = 1/2`. -/
theorem delta_3_10_h_1_2 :
    Record.Seeded (physicalSpectrum (3 / 10) (1 / 2)) 4 50860623e-6 (45 / 8) 4
      56705475e-10 58235425e-10 :=
  RPRing.seeded (model (3 / 10) (1 / 2)) _
      Chains.DimerizedHeisenbergStaggered.delta_3_10_h_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 3/10`, `h = 1/4`. -/
theorem delta_3_10_h_1_4 :
    Record.Seeded (physicalSpectrum (3 / 10) (1 / 4)) 4 10804337e-6 6 4
      29352889e-9 21524135e-9 :=
  RPRing.seeded (model (3 / 10) (1 / 4)) _
      Chains.DimerizedHeisenbergStaggered.delta_3_10_h_1_4_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 3/10`, `h = 1/10`. -/
theorem delta_3_10_h_1_10 :
    Record.Seeded (physicalSpectrum (3 / 10) (1 / 10)) 4 41673859e-7 (51 / 8) 4
      74018104e-9 42356491e-9 :=
  RPRing.seeded (model (3 / 10) (1 / 10)) _
      Chains.DimerizedHeisenbergStaggered.delta_3_10_h_1_10_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/2`, `h = 1/2`. -/
theorem delta_1_2_h_1_2 :
    Record.Seeded (physicalSpectrum (1 / 2) (1 / 2)) 4 14852401e-5 (23 / 4) 4
      17075628e-10 22527699e-10 :=
  RPRing.seeded (model (1 / 2) (1 / 2)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_2_h_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/2`, `h = 1/4`. -/
theorem delta_1_2_h_1_4 :
    Record.Seeded (physicalSpectrum (1 / 2) (1 / 4)) 4 49289131e-6 6 4
      59522899e-10 59002741e-10 :=
  RPRing.seeded (model (1 / 2) (1 / 4)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_2_h_1_4_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain in a staggered field, `δ = 1/2`, `h = 1/10`. -/
theorem delta_1_2_h_1_10 :
    Record.Seeded (physicalSpectrum (1 / 2) (1 / 10)) 4 30139588e-6 (49 / 8) 4
      10217573e-9 89468969e-10 :=
  RPRing.seeded (model (1 / 2) (1 / 10)) _
      Chains.DimerizedHeisenbergStaggered.delta_1_2_h_1_10_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) _ (by omega)).symm

end Leaderboard.Records.DimerizedHeisenbergStaggered
