/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.XYZStaggeredField
public import Leaderboard.Models.XYZStaggeredField

/-! # Records: the spin-½ XYZ chain in a staggered field (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.XYZStaggeredField

open CertifiedGaps Leaderboard.Models.XYZStaggeredField

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 0`, `h = 1`. -/
theorem Jz_0_h_1 :
    Record.Seeded (physicalSpectrum 1 (1/2) 0 1) 6 14030687e-6 (29/4) 6 2130915e-8 18728881e-9 :=
  RPRing.seeded (model 1 (1/2) 0 1) _ Chains.XYZStaggeredField.Jz_0_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 0`, `h = 3/4`. -/
theorem Jz_0_h_3_4 :
    Record.Seeded (physicalSpectrum 1 (1/2) 0 (3/4)) 6 41188601e-7 (17/2) 6 71963789e-9 46311735e-9
      :=
  RPRing.seeded (model 1 (1/2) 0 (3/4)) _ Chains.XYZStaggeredField.Jz_0_h_3_4_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 1/2`, `h = 1`. -/
theorem Jz_1_2_h_1 :
    Record.Seeded (physicalSpectrum 1 (1/2) (1/2) 1) 6 41924622e-6 (11/2) 6 65876083e-10
      73126736e-10 :=
  RPRing.seeded (model 1 (1/2) (1/2) 1) _ Chains.XYZStaggeredField.Jz_1_2_h_1_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 1/2`, `h = 3/4`. -/
theorem Jz_1_2_h_3_4 :
    Record.Seeded (physicalSpectrum 1 (1/2) (1/2) (3/4)) 6 1582701e-5 6 6 1899721e-8 16709555e-9 :=
  RPRing.seeded (model 1 (1/2) (1/2) (3/4)) _ Chains.XYZStaggeredField.Jz_1_2_h_3_4_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 1/2`, `h = 1/2`. -/
theorem Jz_1_2_h_1_2 :
    Record.Seeded (physicalSpectrum 1 (1/2) (1/2) (1/2)) 6 44691872e-7 (27/4) 6 67424713e-9
      43176373e-9 :=
  RPRing.seeded (model 1 (1/2) (1/2) (1/2)) _ Chains.XYZStaggeredField.Jz_1_2_h_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 1/2`, `h = 3/8`. -/
theorem Jz_1_2_h_3_8 :
    Record.Seeded (physicalSpectrum 1 (1/2) (1/2) (3/8)) 6 11928311e-7 (13/2) 6 12618755e-8
      1225505e-7 :=
  RPRing.seeded (model 1 (1/2) (1/2) (3/8)) _ Chains.XYZStaggeredField.Jz_1_2_h_3_8_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 2`, `h = 1/2`. -/
theorem Jz_2_h_1_2 :
    Record.Seeded (physicalSpectrum 1 (1/2) 2 (1/2)) 6 67409414e-6 (15/4) 6 47504491e-10
      39187244e-10 :=
  RPRing.seeded (model 1 (1/2) 2 (1/2)) _ Chains.XYZStaggeredField.Jz_2_h_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 2`, `h = 1/4`. -/
theorem Jz_2_h_1_4 :
    Record.Seeded (physicalSpectrum 1 (1/2) 2 (1/4)) 6 12597329e-6 4 6 30484025e-9 11886804e-9 :=
  RPRing.seeded (model 1 (1/2) 2 (1/4)) _ Chains.XYZStaggeredField.Jz_2_h_1_4_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 2`, `h = 1/8`. -/
theorem Jz_2_h_1_8 :
    Record.Seeded (physicalSpectrum 1 (1/2) 2 (1/8)) 6 30163602e-7 6 6 12684145e-8 27566396e-10 :=
  RPRing.seeded (model 1 (1/2) 2 (1/8)) _ Chains.XYZStaggeredField.Jz_2_h_1_8_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 3`, `h = 1/2`. -/
theorem Jz_3_h_1_2 :
    Record.Seeded (physicalSpectrum 1 (1/2) 3 (1/2)) 6 18210758e-5 3 6 18809717e-10 13308866e-10 :=
  RPRing.seeded (model 1 (1/2) 3 (1/2)) _ Chains.XYZStaggeredField.Jz_3_h_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 3`, `h = 1/4`. -/
theorem Jz_3_h_1_4 :
    Record.Seeded (physicalSpectrum 1 (1/2) 3 (1/4)) 6 22766692e-6 (7/2) 6 20551954e-9 13471147e-10
      :=
  RPRing.seeded (model 1 (1/2) 3 (1/4)) _ Chains.XYZStaggeredField.Jz_3_h_1_4_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

/-- The spin-½ XYZ chain in a staggered field, `Jx = 1`, `Jy = 1/2`, `Jz = 3`, `h = 1/8`. -/
theorem Jz_3_h_1_8 :
    Record.Seeded (physicalSpectrum 1 (1/2) 3 (1/8)) 6 65009339e-7 (11/2) 6 67937386e-9 9183275e-10
      :=
  RPRing.seeded (model 1 (1/2) 3 (1/8)) _ Chains.XYZStaggeredField.Jz_3_h_1_8_valid
    |>.congr (by decide) fun _ _ hLe ↦
      (physicalSpectrum_eq (by norm_num) (by norm_num) (by norm_num) _ hLe).symm

end Leaderboard.Records.XYZStaggeredField
