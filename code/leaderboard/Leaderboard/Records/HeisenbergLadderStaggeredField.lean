/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.HeisenbergLadderStaggeredField
public import Leaderboard.Models.HeisenbergLadderStaggeredField

/-! # Records: the two-leg spin-1/2 Heisenberg ladder in a staggered field (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.HeisenbergLadderStaggeredField

open CertifiedGaps Leaderboard.Models.HeisenbergLadderStaggeredField

/-- Staggered-field Heisenberg ladder, `J⊥ = 1/2`, `h = 3`. -/
theorem Jperp_1_2_h_3 :
    Record.Seeded (physicalSpectrum (1 / 2) 3) 4 2473968e-5 2 4
      53186206e-10 16403345e-9 :=
  RPRing.seeded (model (1 / 2) 3) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_2_h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1/2`, `h = 2`. -/
theorem Jperp_1_2_h_2 :
    Record.Seeded (physicalSpectrum (1 / 2) 2) 4 768797e-5 (9 / 4) 4
      15722907e-9 49291209e-9 :=
  RPRing.seeded (model (1 / 2) 2) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_2_h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1/2`, `h = 3/2`. -/
theorem Jperp_1_2_h_3_2 :
    Record.Seeded (physicalSpectrum (1 / 2) (3 / 2)) 4 3630696e-6 (5 / 2) 4
      32700684e-9 91159778e-9 :=
  RPRing.seeded (model (1 / 2) (3 / 2)) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_2_h_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1`, `h = 3`. -/
theorem Jperp_1_h_3 :
    Record.Seeded (physicalSpectrum 1 3) 4 22557385e-6 (7 / 4) 4
      39528038e-10 18762167e-9 :=
  RPRing.seeded (model 1 3) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1`, `h = 2`. -/
theorem Jperp_1_h_2 :
    Record.Seeded (physicalSpectrum 1 2) 4 10722776e-6 (9 / 4) 4
      12741196e-9 35815114e-9 :=
  RPRing.seeded (model 1 2) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1`, `h = 3/2`. -/
theorem Jperp_1_h_3_2 :
    Record.Seeded (physicalSpectrum 1 (3 / 2)) 4 4550106e-6 (9 / 4) 4
      23306732e-9 78106189e-9 :=
  RPRing.seeded (model 1 (3 / 2)) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_h_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 1`, `h = 1`. -/
theorem Jperp_1_h_1 :
    Record.Seeded (physicalSpectrum 1 1) 4 17176481e-7 (11 / 4) 4
      59929571e-9 14490054e-8 :=
  RPRing.seeded (model 1 1) _
    Chains.HeisenbergLadderStaggeredField.Jperp_1_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 2`, `h = 3`. -/
theorem Jperp_2_h_3 :
    Record.Seeded (physicalSpectrum 2 3) 4 39984336e-6 (7 / 4) 4
      30672101e-10 10400078e-9 :=
  RPRing.seeded (model 2 3) _
    Chains.HeisenbergLadderStaggeredField.Jperp_2_h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 2`, `h = 2`. -/
theorem Jperp_2_h_2 :
    Record.Seeded (physicalSpectrum 2 2) 4 15429454e-6 2 4
      84163881e-10 25780961e-9 :=
  RPRing.seeded (model 2 2) _
    Chains.HeisenbergLadderStaggeredField.Jperp_2_h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 2`, `h = 3/2`. -/
theorem Jperp_2_h_3_2 :
    Record.Seeded (physicalSpectrum 2 (3 / 2)) 4 69737754e-7 2 4
      14948099e-9 54781741e-9 :=
  RPRing.seeded (model 2 (3 / 2)) _
    Chains.HeisenbergLadderStaggeredField.Jperp_2_h_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 2`, `h = 1`. -/
theorem Jperp_2_h_1 :
    Record.Seeded (physicalSpectrum 2 1) 4 31705385e-7 (9 / 4) 4
      34124282e-9 10203719e-8 :=
  RPRing.seeded (model 2 1) _
    Chains.HeisenbergLadderStaggeredField.Jperp_2_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

/-- Staggered-field Heisenberg ladder, `J⊥ = 2`, `h = 3/4`. -/
theorem Jperp_2_h_3_4 :
    Record.Seeded (physicalSpectrum 2 (3 / 4)) 4 16988067e-7 (5 / 2) 4
      58016265e-9 14692917e-8 :=
  RPRing.seeded (model 2 (3 / 4)) _
    Chains.HeisenbergLadderStaggeredField.Jperp_2_h_3_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ _ hLe).symm

end Leaderboard.Records.HeisenbergLadderStaggeredField
