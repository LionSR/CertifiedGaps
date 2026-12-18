/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.RPRing
import Leaderboard.Chains.DimerizedHeisenberg
import CertifiedGaps.Models.DimerizedHeisenbergPhysical

/-! # Records: the dimerized spin-½ Heisenberg chain (physical frame, 2-site cells) -/

namespace Leaderboard.Records.DimerizedHeisenberg

open CertifiedGaps CertifiedGaps.DimerizedHeisenberg

/-- The dimerized spin-½ Heisenberg chain, `δ = 1/2`. -/
theorem delta_1_2 :
    Record.Seeded (physicalSpectrum (1 / 2)) 4 24741506e-6 6 4 11267e-6 12008e-6 :=
  RPRing.seeded (model (1 / 2)) _ Chains.DimerizedHeisenberg.delta_1_2_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain, `δ = 3/10`. -/
theorem delta_3_10 :
    Record.Seeded (physicalSpectrum (3 / 10)) 4 30824555e-7 (13 / 2) 4 95116e-6 51608e-6 :=
  RPRing.seeded (model (3 / 10)) _ Chains.DimerizedHeisenberg.delta_3_10_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain, `δ = 1/4`. -/
theorem delta_1_4 :
    Record.Seeded (physicalSpectrum (1 / 4)) 4 15251257e-7 (29 / 4) 4 165679e-6 51038e-6 :=
  RPRing.seeded (model (1 / 4)) _ Chains.DimerizedHeisenberg.delta_1_4_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain, `δ = 1/10`, from the seed at 20 cells that
`code/models/dimerized_lifted_seed` bounds from twisted traces on rings of at most 10 cells. -/
theorem delta_1_10 :
    Record.Seeded (physicalSpectrum (1 / 10)) 20 86684271e-6 (99 / 4) 20 22778258e-10
      43505263e-10 :=
  RPRing.seeded (model (1 / 10)) _ Chains.DimerizedHeisenberg.delta_1_10_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) (by omega)).symm

/-- The dimerized spin-½ Heisenberg chain, `δ = 1/20`, from the seed at 40 cells that
`code/models/dimerized_lifted_seed` bounds from twisted traces on rings of at most 10 cells. -/
theorem delta_1_20 :
    Record.Seeded (physicalSpectrum (1 / 20)) 40 62967537e-6 (105 / 2) 40 29513271e-10
      60884793e-10 :=
  RPRing.seeded (model (1 / 20)) _ Chains.DimerizedHeisenberg.delta_1_20_valid
    |>.congr (by decide) fun _ hL _ ↦ (physicalSpectrum_eq (by norm_num) (by omega)).symm

end Leaderboard.Records.DimerizedHeisenberg
