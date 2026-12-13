/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
import CertifiedGaps.Seed.SectorMoment
import CertifiedGaps.SpinTwoHeisenberg.TrialBound

/-!
# The projected trace at sixteen sites

Paper V, Section II. At inverse temperature 3 the ordinary three twists use the existing
`ion` scheme. The odd part of the twisted kernel needs a separate power sum, one entry
per quartet. The sector representations and the numerical eighth moments are hypotheses.
-/

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

/-- The spatial twists 1, z and r at inverse temperature 3. Only the unshifted
trace `r` with a 2π/3 rotation remains an external function. -/
def seedTwists (r : ℕ → ℝ) (g : Fin 3) (n : ℕ) : ℝ :=
  shiftedTrace 3 kappa n
    (![gibbsTrace (hamiltonian n) 3, gibbsTrace (twistedHamiltonian n) 3, r n] g)

/-- The difference of the two shifted traces with temporal insertion, divided by
eight. The odd sector contributes one entry per quartet to this moment. -/
def oddMoment (n : ℕ) : ℝ :=
  (shiftedTrace 3 kappa n (insertedTrace (hamiltonian n) 3) -
    shiftedTrace 3 kappa n (insertedTrace (twistedHamiltonian n) 3)) / 8

private theorem plainMoment (n : ℕ) :
    sectorMoment SectorScheme.plain (fun _ ↦ oddMoment) 0 n = oddMoment n :=
  show (∑ _ : Fin 1, (((1 : ℚ) : ℝ) * oddMoment n)) = oddMoment n by simp

/-- The two ordinary inverse rows cancel the third twist in `A + 2 B`. The two
inserted traces contribute `6 X`. This is an identity at every length. -/
theorem seedSplit (r : ℕ → ℝ) (n : ℕ) :
    F kappa n 3 = sectorMoment SectorScheme.ion (seedTwists r) 0 n +
      2 * sectorMoment SectorScheme.ion (seedTwists r) 1 n + 6 * oddMoment n := by
  dsimp [sectorMoment, SectorScheme.ion]
  norm_num [Fin.sum_univ_three, seedTwists, F, projectedTrace, oddMoment, shiftedTrace]
  ring

/-- Section II of Paper V. The spectral hypotheses concern lengths 8 and 16 together.
Only length 8 requires numerical ceilings. -/
theorem seed16 (r : ℕ → ℝ)
    (ordinary : SectorApprox SectorScheme.ion (seedTwists r) {8, 16})
    (twisted : SectorApprox SectorScheme.plain (fun _ ↦ oddMoment) {8, 16})
    (hA : sectorMoment SectorScheme.ion (seedTwists r) 0 8 ≤ 1.602348)
    (hB : sectorMoment SectorScheme.ion (seedTwists r) 1 8 ≤ 0.258885)
    (hX : oddMoment 8 ≤ 0.270948) : F kappa 16 3 ≤ 3.14204 :=
  have h₈ : Even 8 := ⟨4, rfl⟩
  have a := sectorDouble SectorScheme.ion_valid ordinary 0 h₈ (by norm_num) hA
  have b := sectorDouble SectorScheme.ion_valid ordinary 1 h₈ (by norm_num) hB
  have x := sectorDouble SectorScheme.plain_valid twisted 0 h₈
    (by norm_num) ((plainMoment _).trans_le hX)
  have hx := (plainMoment _).symm.trans_le x
  (seedSplit r (8 * 2)).trans_le <|
    (add_le_add (add_le_add a (mul_le_mul_of_nonneg_left b (by norm_num)))
      (mul_le_mul_of_nonneg_left hx (by norm_num))).trans (by norm_num)

end CertifiedGaps.SpinTwoHeisenberg

end
