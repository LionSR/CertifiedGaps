/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.SpinOneStaggeredField
public import Leaderboard.Models.SpinOneStaggeredField

/-! # Records: the spin-1 Heisenberg chain in a staggered field (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.SpinOneStaggeredField

open CertifiedGaps Leaderboard.Models.SpinOneStaggeredField

/-- The spin-1 Heisenberg chain in a staggered field, `h = 4`. -/
theorem h_4 :
    Record.Seeded (physicalSpectrum 4) 6 34032741e-5 (7 / 4) 6 2810706e-10 1280382e-9 :=
  RPRing.seeded (model 4) _ Chains.SpinOneStaggeredField.h_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 3`. -/
theorem h_3 :
    Record.Seeded (physicalSpectrum 3) 6 10853046e-5 (15 / 8) 6 84000306e-11 40100953e-10 :=
  RPRing.seeded (model 3) _ Chains.SpinOneStaggeredField.h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 2`. -/
theorem h_2 :
    Record.Seeded (physicalSpectrum 2) 6 31436596e-6 (17 / 8) 6 35001765e-10 13332443e-9 :=
  RPRing.seeded (model 2) _ Chains.SpinOneStaggeredField.h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 3/2`. -/
theorem h_3_2 :
    Record.Seeded (physicalSpectrum (3 / 2)) 6 13378797e-6 (9 / 4) 6 84140579e-10 30082198e-9 :=
  RPRing.seeded (model (3 / 2)) _ Chains.SpinOneStaggeredField.h_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 1`. -/
theorem h_1 :
    Record.Seeded (physicalSpectrum 1) 6 47089284e-7 (5 / 2) 6 25360165e-9 74631136e-9 :=
  RPRing.seeded (model 1) _ Chains.SpinOneStaggeredField.h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 3/4`. -/
theorem h_3_4 :
    Record.Seeded (physicalSpectrum (3 / 4)) 6 21896782e-7 (11 / 4) 6 50510603e-9 12769078e-8 :=
  RPRing.seeded (model (3 / 4)) _ Chains.SpinOneStaggeredField.h_3_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

/-- The spin-1 Heisenberg chain in a staggered field, `h = 7/10`. -/
theorem h_7_10 :
    Record.Seeded (physicalSpectrum (7 / 10)) 6 1770171e-6 (23 / 8) 6 59773343e-9 14230996e-8 :=
  RPRing.seeded (model (7 / 10)) _ Chains.SpinOneStaggeredField.h_7_10_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

end Leaderboard.Records.SpinOneStaggeredField
