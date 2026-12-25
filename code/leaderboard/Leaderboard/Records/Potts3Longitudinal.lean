/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.Record
public import Leaderboard.RPRing
public import Leaderboard.Models.Potts3Longitudinal
public import Leaderboard.Chains.Potts3Longitudinal

/-!
# Leaderboard records: 3-state Potts chain in transverse and longitudinal fields

Seeded uniform spectral gap records for the periodic 3-state quantum Potts chain
`Leaderboard.Models.Potts3Longitudinal.model g h` (`g ≥ 0`, `h > 0`) in the physical
computational basis, covering every even ring length `L ≥ 4` sites.
-/

@[expose] public section

namespace Leaderboard.Records.Potts3Longitudinal

open CertifiedGaps Leaderboard.Models.Potts3Longitudinal
open Leaderboard.Chains.Potts3Longitudinal

/-- 3-state Potts chain, `g = 1/2`, `h = 1`. -/
theorem g_1_2_h_1 :
    Record.Seeded (model (1 / 2) 1).spectrum 4 10707229e-1 (17 / 8) 4
      21514205e-14 33332709e-14 :=
  RPRing.seeded (model (1 / 2) 1) _
    Chains.Potts3Longitudinal.g_1_2_h_1_valid

/-- 3-state Potts chain, `g = 1/2`, `h = 1/2`. -/
theorem g_1_2_h_1_2 :
    Record.Seeded (model (1 / 2) (1 / 2)).spectrum 4 33114755e-3 (9 / 4) 4
      12628396e-12 42959853e-13 :=
  RPRing.seeded (model (1 / 2) (1 / 2)) _
    Chains.Potts3Longitudinal.g_1_2_h_1_2_valid

/-- 3-state Potts chain, `g = 1/2`, `h = 1/4`. -/
theorem g_1_2_h_1_4 :
    Record.Seeded (model (1 / 2) (1 / 4)).spectrum 4 18351457e-4 (27 / 8) 4
      27226818e-11 12633344e-14 :=
  RPRing.seeded (model (1 / 2) (1 / 4)) _
    Chains.Potts3Longitudinal.g_1_2_h_1_4_valid

/-- 3-state Potts chain, `g = 1/2`, `h = 1/8`. -/
theorem g_1_2_h_1_8 :
    Record.Seeded (model (1 / 2) (1 / 8)).spectrum 4 27740824e-5 (11 / 2) 4
      17971818e-10 49422519e-14 :=
  RPRing.seeded (model (1 / 2) (1 / 8)) _
    Chains.Potts3Longitudinal.g_1_2_h_1_8_valid

/-- 3-state Potts chain, `g = 3/4`, `h = 1`. -/
theorem g_3_4_h_1 :
    Record.Seeded (model (3 / 4) 1).spectrum 4 34303469e-3 (7 / 4) 4
      53383712e-13 11403812e-12 :=
  RPRing.seeded (model (3 / 4) 1) _
    Chains.Potts3Longitudinal.g_3_4_h_1_valid

/-- 3-state Potts chain, `g = 3/4`, `h = 1/2`. -/
theorem g_3_4_h_1_2 :
    Record.Seeded (model (3 / 4) (1 / 2)).spectrum 4 1485721e-3 (15 / 8) 4
      25247342e-11 13686324e-11 :=
  RPRing.seeded (model (3 / 4) (1 / 2)) _
    Chains.Potts3Longitudinal.g_3_4_h_1_2_valid

/-- 3-state Potts chain, `g = 3/4`, `h = 1/4`. -/
theorem g_3_4_h_1_4 :
    Record.Seeded (model (3 / 4) (1 / 4)).spectrum 4 90613843e-6 (5 / 2) 4
      54365789e-10 70543128e-12 :=
  RPRing.seeded (model (3 / 4) (1 / 4)) _
    Chains.Potts3Longitudinal.g_3_4_h_1_4_valid

/-- 3-state Potts chain, `g = 3/4`, `h = 1/8`. -/
theorem g_3_4_h_1_8 :
    Record.Seeded (model (3 / 4) (1 / 8)).spectrum 4 15484718e-6 (31 / 8) 4
      30705394e-9 89919189e-12 :=
  RPRing.seeded (model (3 / 4) (1 / 8)) _
    Chains.Potts3Longitudinal.g_3_4_h_1_8_valid

/-- 3-state Potts chain, `g = 1`, `h = 1`. -/
theorem g_1_h_1 :
    Record.Seeded (model 1 1).spectrum 4 28772169e-4 (3 / 2) 4
      53929747e-12 14182899e-11 :=
  RPRing.seeded (model 1 1) _
    Chains.Potts3Longitudinal.g_1_h_1_valid

/-- 3-state Potts chain, `g = 1`, `h = 1/2`. -/
theorem g_1_h_1_2 :
    Record.Seeded (model 1 (1 / 2)).spectrum 4 14932318e-5 (13 / 8) 4
      2317018e-9 15912117e-10 :=
  RPRing.seeded (model 1 (1 / 2)) _
    Chains.Potts3Longitudinal.g_1_h_1_2_valid

/-- 3-state Potts chain, `g = 1`, `h = 1/4`. -/
theorem g_1_h_1_4 :
    Record.Seeded (model 1 (1 / 4)).spectrum 4 13667421e-6 (17 / 8) 4
      3334678e-8 24538191e-10 :=
  RPRing.seeded (model 1 (1 / 4)) _
    Chains.Potts3Longitudinal.g_1_h_1_4_valid

/-- 3-state Potts chain, `g = 1`, `h = 1/8`. -/
theorem g_1_h_1_8 :
    Record.Seeded (model 1 (1 / 8)).spectrum 4 19939823e-7 (27 / 8) 4
      16794685e-8 22066196e-10 :=
  RPRing.seeded (model 1 (1 / 8)) _
    Chains.Potts3Longitudinal.g_1_h_1_8_valid

/-- 3-state Potts chain, `g = 3/2`, `h = 1`. -/
theorem g_3_2_h_1 :
    Record.Seeded (model (3 / 2) 1).spectrum 4 17175335e-5 (5 / 4) 4
      12095835e-10 21656613e-10 :=
  RPRing.seeded (model (3 / 2) 1) _
    Chains.Potts3Longitudinal.g_3_2_h_1_valid

/-- 3-state Potts chain, `g = 3/2`, `h = 1/2`. -/
theorem g_3_2_h_1_2 :
    Record.Seeded (model (3 / 2) (1 / 2)).spectrum 4 10827389e-6 (11 / 8) 4
      28892838e-9 21956665e-9 :=
  RPRing.seeded (model (3 / 2) (1 / 2)) _
    Chains.Potts3Longitudinal.g_3_2_h_1_2_valid

/-- 3-state Potts chain, `g = 3/2`, `h = 1/4`. -/
theorem g_3_2_h_1_4 :
    Record.Seeded (model (3 / 2) (1 / 4)).spectrum 4 16965988e-7 (15 / 8) 4
      16428989e-8 37653019e-9 :=
  RPRing.seeded (model (3 / 2) (1 / 4)) _
    Chains.Potts3Longitudinal.g_3_2_h_1_4_valid

/-- 3-state Potts chain, `g = 2`, `h = 1`. -/
theorem g_2_h_1 :
    Record.Seeded (model 2 1).spectrum 4 41927241e-6 (9 / 8) 4
      63514164e-10 75376689e-10 :=
  RPRing.seeded (model 2 1) _
    Chains.Potts3Longitudinal.g_2_h_1_valid

/-- 3-state Potts chain, `g = 2`, `h = 1/2`. -/
theorem g_2_h_1_2 :
    Record.Seeded (model 2 (1 / 2)).spectrum 4 60403753e-7 (5 / 4) 4
      50837615e-9 35061256e-9 :=
  RPRing.seeded (model 2 (1 / 2)) _
    Chains.Potts3Longitudinal.g_2_h_1_2_valid

/-- 3-state Potts chain, `g = 2`, `h = 1/4`. -/
theorem g_2_h_1_4 :
    Record.Seeded (model 2 (1 / 4)).spectrum 4 32984016e-7 (11 / 8) 4
      95036595e-9 42623855e-9 :=
  RPRing.seeded (model 2 (1 / 4)) _
    Chains.Potts3Longitudinal.g_2_h_1_4_valid

/-- 3-state Potts chain, `g = 2`, `h = 1/8`. -/
theorem g_2_h_1_8 :
    Record.Seeded (model 2 (1 / 8)).spectrum 4 29377199e-7 (11 / 8) 4
      10390405e-8 46022276e-9 :=
  RPRing.seeded (model 2 (1 / 8)) _
    Chains.Potts3Longitudinal.g_2_h_1_8_valid

end Leaderboard.Records.Potts3Longitudinal
