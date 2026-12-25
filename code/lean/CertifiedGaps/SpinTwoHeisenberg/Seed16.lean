/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.SectorMoment
public import CertifiedGaps.SpinTwoHeisenberg.SectorTransfer
public import CertifiedGaps.SpinTwoHeisenberg.TrialBound

/-!
# The projected trace at sixteen sites

Paper V, Section II. At inverse temperature 3 the ordinary three twists use the existing
`ion` scheme. The odd part of the twisted kernel needs a separate power sum, one entry
per quartet. This odd power sum and the numerical eighth moments remain hypotheses.
-/

@[expose] public section

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

/-- The three ordinary traces shifted at inverse temperature 3. -/
def seedTwists (g : Fin 3) (n : ℕ) : ℝ := shiftedTrace 3 kappa n (traces 3 g n)

/-- Scaling the ordinary transfer by the energy shift preserves its sector scheme. -/
theorem seedApprox : SectorApprox SectorScheme.ion seedTwists {8, 16} := by
  have h := exists_ion_approx (β := 3) (by norm_num) {8, 16} (by simp)
  exact (h.scale (Real.exp_pos (-(3 * kappa)))).congr fun g n _ ↦
    (shiftedTrace_eq_pow 3 kappa n (traces 3 g n)).symm

/-- The difference of the two shifted traces with temporal insertion, divided by
eight. The odd sector contributes one entry per quartet to this moment. -/
def oddMoment (n : ℕ) : ℝ :=
  (shiftedTrace 3 kappa n (insertedTrace (hamiltonian n) 3) -
    shiftedTrace 3 kappa n (insertedTrace (twistedHamiltonian n) 3)) / 8

/-- The two ordinary inverse rows cancel the third twist in `A + 2 B`. The two
inserted traces contribute `6 X`. This is an identity at every length. -/
theorem seedSplit (n : ℕ) :
    F kappa n 3 = sectorMoment SectorScheme.ion seedTwists 0 n +
      2 * sectorMoment SectorScheme.ion seedTwists 1 n + 6 * oddMoment n := by
  dsimp [sectorMoment, SectorScheme.ion]
  norm_num [Fin.sum_univ_three, seedTwists, traces, F, projectedTrace, oddMoment, shiftedTrace]
  ring

/-- Section II of Paper V. The odd moment needs a common power sum at lengths
8 and 16. All three numerical ceilings are at length 8. -/
theorem seed16 (twisted : PowerSumApprox oddMoment {8, 16})
    (hA : sectorMoment SectorScheme.ion seedTwists 0 8 ≤ 1.602348)
    (hB : sectorMoment SectorScheme.ion seedTwists 1 8 ≤ 0.258885)
    (hX : oddMoment 8 ≤ 0.270948) : F kappa 16 3 ≤ 3.14204 :=
  have h₈ : Even 8 := ⟨4, rfl⟩
  have a := (seedApprox.moment SectorScheme.ion_valid 0).double (n := 8) h₈ (by norm_num) hA
  have b := (seedApprox.moment SectorScheme.ion_valid 1).double (n := 8) h₈ (by norm_num) hB
  have hx := twisted.double (n := 8) h₈ (by norm_num) hX
  (seedSplit (8 * 2)).trans_le <|
    (add_le_add (add_le_add a (mul_le_mul_of_nonneg_left b (by norm_num)))
      (mul_le_mul_of_nonneg_left hx (by norm_num))).trans (by norm_num)

end CertifiedGaps.SpinTwoHeisenberg

end
