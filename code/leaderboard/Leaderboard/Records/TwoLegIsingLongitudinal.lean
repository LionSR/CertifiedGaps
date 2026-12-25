/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.TwoLegIsingLongitudinal
public import Leaderboard.Models.TwoLegIsingLongitudinal

/-! # Records: the two-leg Ising ladder in transverse and longitudinal fields -/

@[expose] public section

namespace Leaderboard.Records.TwoLegIsingLongitudinal

open CertifiedGaps Leaderboard.Models.TwoLegIsingLongitudinal

/-- Two-leg Ising ladder, `g = 1/2`, `h = 1`. -/
theorem g_1_2_h_1 :
    Record.Seeded (model (1 / 2) 1).spectrum 4 18123584e-1 (19 / 8) 4
      32256231e-15 24829498e-14 :=
  RPRing.seeded (model (1 / 2) 1) _ Chains.TwoLegIsingLongitudinal.g_1_2_h_1_valid

/-- Two-leg Ising ladder, `g = 1/2`, `h = 1/2`. -/
theorem g_1_2_h_1_2 :
    Record.Seeded (model (1 / 2) (1 / 2)).spectrum 4 35468366e-2 (5 / 2) 4
      15577568e-14 12715046e-13 :=
  RPRing.seeded (model (1 / 2) (1 / 2)) _ Chains.TwoLegIsingLongitudinal.g_1_2_h_1_2_valid

/-- Two-leg Ising ladder, `g = 1/2`, `h = 1/4`. -/
theorem g_1_2_h_1_4 :
    Record.Seeded (model (1 / 2) (1 / 4)).spectrum 4 4929313e-2 (27 / 8) 4
      39033035e-13 78107551e-13 :=
  RPRing.seeded (model (1 / 2) (1 / 4)) _ Chains.TwoLegIsingLongitudinal.g_1_2_h_1_4_valid

/-- Two-leg Ising ladder, `g = 1/2`, `h = 1/8`. -/
theorem g_1_2_h_1_8 :
    Record.Seeded (model (1 / 2) (1 / 8)).spectrum 4 25496122e-5 4 4
      75287059e-11 15054477e-10 :=
  RPRing.seeded (model (1 / 2) (1 / 8)) _ Chains.TwoLegIsingLongitudinal.g_1_2_h_1_8_valid

/-- Two-leg Ising ladder, `g = 1`, `h = 1`. -/
theorem g_1_h_1 :
    Record.Seeded (model 1 1).spectrum 4 22171719e-3 (15 / 8) 4
      36742247e-13 19945953e-12 :=
  RPRing.seeded (model 1 1) _ Chains.TwoLegIsingLongitudinal.g_1_h_1_valid

/-- Two-leg Ising ladder, `g = 1`, `h = 1/2`. -/
theorem g_1_h_1_2 :
    Record.Seeded (model 1 (1 / 2)).spectrum 4 26379528e-4 (15 / 8) 4
      27260682e-12 16887427e-11 :=
  RPRing.seeded (model 1 (1 / 2)) _ Chains.TwoLegIsingLongitudinal.g_1_h_1_2_valid

/-- Two-leg Ising ladder, `g = 1`, `h = 1/4`. -/
theorem g_1_h_1_4 :
    Record.Seeded (model 1 (1 / 4)).spectrum 4 49688526e-5 (19 / 8) 4
      37883501e-11 77897934e-11 :=
  RPRing.seeded (model 1 (1 / 4)) _ Chains.TwoLegIsingLongitudinal.g_1_h_1_4_valid

/-- Two-leg Ising ladder, `g = 1`, `h = 1/8`. -/
theorem g_1_h_1_8 :
    Record.Seeded (model 1 (1 / 8)).spectrum 4 13011497e-5 4 4
      14714922e-10 29414303e-10 :=
  RPRing.seeded (model 1 (1 / 8)) _ Chains.TwoLegIsingLongitudinal.g_1_h_1_8_valid

/-- Two-leg Ising ladder, `g = 3/2`, `h = 1`. -/
theorem g_3_2_h_1 :
    Record.Seeded (model (3 / 2) 1).spectrum 4 10391044e-4 (3 / 2) 4
      64221659e-12 43018236e-11 :=
  RPRing.seeded (model (3 / 2) 1) _ Chains.TwoLegIsingLongitudinal.g_3_2_h_1_valid

/-- Two-leg Ising ladder, `g = 3/2`, `h = 1/2`. -/
theorem g_3_2_h_1_2 :
    Record.Seeded (model (3 / 2) (1 / 2)).spectrum 4 18199671e-5 (13 / 8) 4
      6077159e-10 23546046e-10 :=
  RPRing.seeded (model (3 / 2) (1 / 2)) _ Chains.TwoLegIsingLongitudinal.g_3_2_h_1_2_valid

/-- Two-leg Ising ladder, `g = 3/2`, `h = 1/4`. -/
theorem g_3_2_h_1_4 :
    Record.Seeded (model (3 / 2) (1 / 4)).spectrum 4 32321277e-6 2 4
      55117595e-10 11840546e-9 :=
  RPRing.seeded (model (3 / 2) (1 / 4)) _ Chains.TwoLegIsingLongitudinal.g_3_2_h_1_4_valid

/-- Two-leg Ising ladder, `g = 3/2`, `h = 1/8`. -/
theorem g_3_2_h_1_8 :
    Record.Seeded (model (3 / 2) (1 / 8)).spectrum 4 72317656e-7 (25 / 8) 4
      24117245e-9 47763253e-9 :=
  RPRing.seeded (model (3 / 2) (1 / 8)) _ Chains.TwoLegIsingLongitudinal.g_3_2_h_1_8_valid

/-- Two-leg Ising ladder, `g = 2`, `h = 1`. -/
theorem g_2_h_1 :
    Record.Seeded (model 2 1).spectrum 4 22567396e-5 (11 / 8) 4
      4598214e-10 19136702e-10 :=
  RPRing.seeded (model 2 1) _ Chains.TwoLegIsingLongitudinal.g_2_h_1_valid

/-- Two-leg Ising ladder, `g = 2`, `h = 1/2`. -/
theorem g_2_h_1_2 :
    Record.Seeded (model 2 (1 / 2)).spectrum 4 2727778e-5 (3 / 2) 4
      50089005e-10 14833255e-9 :=
  RPRing.seeded (model 2 (1 / 2)) _ Chains.TwoLegIsingLongitudinal.g_2_h_1_2_valid

/-- Two-leg Ising ladder, `g = 2`, `h = 1/4`. -/
theorem g_2_h_1_4 :
    Record.Seeded (model 2 (1 / 4)).spectrum 4 39590696e-7 (15 / 8) 4
      37679881e-9 81183906e-9 :=
  RPRing.seeded (model 2 (1 / 4)) _ Chains.TwoLegIsingLongitudinal.g_2_h_1_4_valid

/-- Two-leg Ising ladder, `g = 3`, `h = 1`. -/
theorem g_3_h_1 :
    Record.Seeded (model 3 1).spectrum 4 29423938e-6 (9 / 8) 4
      38410226e-10 14172247e-9 :=
  RPRing.seeded (model 3 1) _ Chains.TwoLegIsingLongitudinal.g_3_h_1_valid

/-- Two-leg Ising ladder, `g = 3`, `h = 1/2`. -/
theorem g_3_h_1_2 :
    Record.Seeded (model 3 (1 / 2)).spectrum 4 48977702e-7 (5 / 4) 4
      25611106e-9 71691984e-9 :=
  RPRing.seeded (model 3 (1 / 2)) _ Chains.TwoLegIsingLongitudinal.g_3_h_1_2_valid

/-- Two-leg Ising ladder, `g = 3`, `h = 1/4`. -/
theorem g_3_h_1_4 :
    Record.Seeded (model 3 (1 / 4)).spectrum 4 12849938e-7 (3 / 2) 4
      71611042e-9 1604032e-7 :=
  RPRing.seeded (model 3 (1 / 4)) _ Chains.TwoLegIsingLongitudinal.g_3_h_1_4_valid

end Leaderboard.Records.TwoLegIsingLongitudinal
