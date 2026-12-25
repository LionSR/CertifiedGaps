/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.XYZField
public import Leaderboard.Models.XYZField

/-! # Records: the spin-1/2 XYZ chain in a magnetic field -/

@[expose] public section

namespace Leaderboard.Records.XYZField

open CertifiedGaps Leaderboard.Models.XYZField

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/4`, `h = 3/2`. -/
theorem Jz_m1_4_h_3_2 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 4) (3 / 2)).spectrum
      8 30794891e-6 (17 / 8) 8 8429503e-9 10350055e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 4) (3 / 2)) _
    Chains.XYZField.Jz_m1_4_h_3_2_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/4`, `h = 1`. -/
theorem Jz_m1_4_h_1 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 4) 1).spectrum
      8 57180044e-7 (5 / 2) 8 52549766e-9 37710852e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 4) 1) _
    Chains.XYZField.Jz_m1_4_h_1_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/4`, `h = 3/4`. -/
theorem Jz_m1_4_h_3_4 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 4) (3 / 4)).spectrum
      8 17400844e-7 (25 / 8) 8 15163398e-8 53958648e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 4) (3 / 4)) _
    Chains.XYZField.Jz_m1_4_h_3_4_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/2`, `h = 3/2`. -/
theorem Jz_m1_2_h_3_2 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 2) (3 / 2)).spectrum
      8 71821429e-6 (15 / 8) 8 36208642e-10 45373689e-10 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 2) (3 / 2)) _
    Chains.XYZField.Jz_m1_2_h_3_2_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/2`, `h = 1`. -/
theorem Jz_m1_2_h_1 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 2) 1).spectrum
      8 13402957e-6 2 8 19710767e-9 22170912e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 2) 1) _
    Chains.XYZField.Jz_m1_2_h_1_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/2`, `h = 3/4`. -/
theorem Jz_m1_2_h_3_4 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 2) (3 / 4)).spectrum
      8 5538767e-6 (9 / 4) 8 55306368e-9 37191325e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 2) (3 / 4)) _
    Chains.XYZField.Jz_m1_2_h_3_4_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1/2`, `h = 1/2`. -/
theorem Jz_m1_2_h_1_2 :
    Record.Seeded (model (-1) (1 / 2) (-1 / 2) (1 / 2)).spectrum
      8 12602773e-7 (23 / 8) 8 17877551e-8 53189041e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1 / 2) (1 / 2)) _
    Chains.XYZField.Jz_m1_2_h_1_2_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1`, `h = 3/2`. -/
theorem Jz_m1_h_3_2 :
    Record.Seeded (model (-1) (1 / 2) (-1) (3 / 2)).spectrum
      8 24633193e-5 (3 / 2) 8 88044893e-11 14851378e-10 :=
  RPRing.seeded (model (-1) (1 / 2) (-1) (3 / 2)) _
    Chains.XYZField.Jz_m1_h_3_2_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1`, `h = 1`. -/
theorem Jz_m1_h_1 :
    Record.Seeded (model (-1) (1 / 2) (-1) 1).spectrum
      8 67317588e-6 (13 / 8) 8 42540394e-10 44608335e-10 :=
  RPRing.seeded (model (-1) (1 / 2) (-1) 1) _
    Chains.XYZField.Jz_m1_h_1_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1`, `h = 3/4`. -/
theorem Jz_m1_h_3_4 :
    Record.Seeded (model (-1) (1 / 2) (-1) (3 / 4)).spectrum
      8 24641175e-6 (13 / 8) 8 10707707e-9 12639167e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1) (3 / 4)) _
    Chains.XYZField.Jz_m1_h_3_4_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1`, `h = 1/2`. -/
theorem Jz_m1_h_1_2 :
    Record.Seeded (model (-1) (1 / 2) (-1) (1 / 2)).spectrum
      8 8865766e-6 (7 / 4) 8 3423442e-8 27010004e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1) (1 / 2)) _
    Chains.XYZField.Jz_m1_h_1_2_valid

/-- The spin-1/2 XYZ chain in a magnetic field, `Jx = -1`, `Jy = 1/2`, `Jz = -1`, `h = 1/4`. -/
theorem Jz_m1_h_1_4 :
    Record.Seeded (model (-1) (1 / 2) (-1) (1 / 4)).spectrum
      8 15527522e-7 (17 / 8) 8 16104742e-8 55740771e-9 :=
  RPRing.seeded (model (-1) (1 / 2) (-1) (1 / 4)) _
    Chains.XYZField.Jz_m1_h_1_4_valid

end Leaderboard.Records.XYZField
