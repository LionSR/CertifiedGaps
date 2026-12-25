/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.SpinOneXXZStaggeredField
public import Leaderboard.Models.SpinOneXXZStaggeredField

/-! # Records: the spin-one XXZ chain in a staggered field (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.SpinOneXXZStaggeredField

open CertifiedGaps Leaderboard.Models.SpinOneXXZStaggeredField

/-- The spin-one XXZ chain in a staggered field, `Δ = 0`, `h = 4`. -/
theorem D_0_h_4 :
    Record.Seeded (physicalSpectrum 0 4)
      6 69777394e-6 (9 / 4) 6 15103503e-10 61271848e-10 :=
  RPRing.seeded (model 0 4) _
      Chains.SpinOneXXZStaggeredField.D_0_h_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 0`, `h = 3`. -/
theorem D_0_h_3 :
    Record.Seeded (physicalSpectrum 0 3)
      6 14862055e-6 (5 / 2) 6 66597464e-10 27657113e-9 :=
  RPRing.seeded (model 0 3) _
      Chains.SpinOneXXZStaggeredField.D_0_h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 0`, `h = 5/2`. -/
theorem D_0_h_5_2 :
    Record.Seeded (physicalSpectrum 0 (5 / 2))
      6 67112813e-7 (23 / 8) 6 17659737e-9 55651827e-9 :=
  RPRing.seeded (model 0 (5 / 2)) _
      Chains.SpinOneXXZStaggeredField.D_0_h_5_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 0`, `h = 2`. -/
theorem D_0_h_2 :
    Record.Seeded (physicalSpectrum 0 2)
      6 19457797e-7 (7 / 2) 6 55849496e-9 13585626e-8 :=
  RPRing.seeded (model 0 2) _
      Chains.SpinOneXXZStaggeredField.D_0_h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 1/2`, `h = 3`. -/
theorem D_1_2_h_3 :
    Record.Seeded (physicalSpectrum (1 / 2) 3)
      6 43472237e-6 (17 / 8) 6 21613021e-10 98701794e-10 :=
  RPRing.seeded (model (1 / 2) 3) _
      Chains.SpinOneXXZStaggeredField.D_1_2_h_3_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 1/2`, `h = 2`. -/
theorem D_1_2_h_2 :
    Record.Seeded (physicalSpectrum (1 / 2) 2)
      6 95657144e-7 (5 / 2) 6 11838654e-9 40932632e-9 :=
  RPRing.seeded (model (1 / 2) 2) _
      Chains.SpinOneXXZStaggeredField.D_1_2_h_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 1/2`, `h = 3/2`. -/
theorem D_1_2_h_3_2 :
    Record.Seeded (physicalSpectrum (1 / 2) (3 / 2))
      6 32460095e-7 (23 / 8) 6 3604119e-8 99010283e-9 :=
  RPRing.seeded (model (1 / 2) (3 / 2)) _
      Chains.SpinOneXXZStaggeredField.D_1_2_h_3_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 1/2`, `h = 5/4`. -/
theorem D_1_2_h_5_4 :
    Record.Seeded (physicalSpectrum (1 / 2) (5 / 4))
      6 12124793e-7 (27 / 8) 6 72445321e-9 16319086e-8 :=
  RPRing.seeded (model (1 / 2) (5 / 4)) _
      Chains.SpinOneXXZStaggeredField.D_1_2_h_5_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 2`, `h = 1`. -/
theorem D_2_h_1 :
    Record.Seeded (physicalSpectrum 2 1)
      6 46445876e-6 (7 / 4) 6 19514441e-10 92779299e-10 :=
  RPRing.seeded (model 2 1) _
      Chains.SpinOneXXZStaggeredField.D_2_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 2`, `h = 1/2`. -/
theorem D_2_h_1_2 :
    Record.Seeded (physicalSpectrum 2 (1 / 2))
      6 22339693e-6 (15 / 8) 6 48755036e-10 1857258e-8 :=
  RPRing.seeded (model 2 (1 / 2)) _
      Chains.SpinOneXXZStaggeredField.D_2_h_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 2`, `h = 1/4`. -/
theorem D_2_h_1_4 :
    Record.Seeded (physicalSpectrum 2 (1 / 4))
      6 10772831e-6 (17 / 8) 6 14395839e-9 34711113e-9 :=
  RPRing.seeded (model 2 (1 / 4)) _
      Chains.SpinOneXXZStaggeredField.D_2_h_1_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 2`, `h = 1/8`. -/
theorem D_2_h_1_8 :
    Record.Seeded (physicalSpectrum 2 (1 / 8))
      6 47306385e-7 (7 / 2) 6 34922072e-9 68790872e-9 :=
  RPRing.seeded (model 2 (1 / 8)) _
      Chains.SpinOneXXZStaggeredField.D_2_h_1_8_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 2`, `h = 1/16`. -/
theorem D_2_h_1_16 :
    Record.Seeded (physicalSpectrum 2 (1 / 16))
      6 1975122e-6 (55 / 8) 6 66242153e-9 12821126e-8 :=
  RPRing.seeded (model 2 (1 / 16)) _
      Chains.SpinOneXXZStaggeredField.D_2_h_1_16_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1`. -/
theorem D_3_h_1 :
    Record.Seeded (physicalSpectrum 3 1)
      6 28433161e-5 (3 / 2) 6 34654207e-11 15277014e-10 :=
  RPRing.seeded (model 3 1) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1/2`. -/
theorem D_3_h_1_2 :
    Record.Seeded (physicalSpectrum 3 (1 / 2))
      6 11425969e-5 (3 / 2) 6 93306716e-11 37551759e-10 :=
  RPRing.seeded (model 3 (1 / 2)) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1/4`. -/
theorem D_3_h_1_4 :
    Record.Seeded (physicalSpectrum 3 (1 / 4))
      6 57743153e-6 (19 / 8) 6 32882962e-10 65830055e-10 :=
  RPRing.seeded (model 3 (1 / 4)) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_4_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1/8`. -/
theorem D_3_h_1_8 :
    Record.Seeded (physicalSpectrum 3 (1 / 8))
      6 27161888e-6 (17 / 4) 6 69085751e-10 13777452e-9 :=
  RPRing.seeded (model 3 (1 / 8)) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_8_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1/16`. -/
theorem D_3_h_1_16 :
    Record.Seeded (physicalSpectrum 3 (1 / 16))
      6 14334798e-6 (31 / 4) 6 12791059e-9 25442237e-9 :=
  RPRing.seeded (model 3 (1 / 16)) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_16_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

/-- The spin-one XXZ chain in a staggered field, `Δ = 3`, `h = 1/32`. -/
theorem D_3_h_1_32 :
    Record.Seeded (physicalSpectrum 3 (1 / 32))
      6 48555343e-7 12 6 34113052e-9 67354852e-9 :=
  RPRing.seeded (model 3 (1 / 32)) _
      Chains.SpinOneXXZStaggeredField.D_3_h_1_32_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq (by norm_num) _ hLe).symm

end Leaderboard.Records.SpinOneXXZStaggeredField
