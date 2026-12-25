/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import Leaderboard.RPRing
public import Leaderboard.Chains.ClusterChain
public import Leaderboard.Models.ClusterChain

/-! # Records: the cluster chain in a transverse field (physical frame) -/

@[expose] public section

namespace Leaderboard.Records.ClusterChain

open Leaderboard.Models.ClusterChain

/-- The cluster chain in a transverse field, `g = 1/2`. -/
theorem g_1_2 :
    Record.Seeded (physicalSpectrum (1 / 2)) 128 1446278500000000000000000000000000000
      (175 / 2) 128 44636947e-45 30980687e-44 :=
  RPRing.seeded (model (1 / 2)) _ Chains.ClusterChain.g_1_2_valid
    |>.congr (by decide) fun _ _ hLe ↦ (physicalSpectrum_eq _ hLe).symm

end Leaderboard.Records.ClusterChain
