/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.PurityCriterion
public import CertifiedGaps.Transfer.BoltzmannMoments
public import CertifiedGaps.SpinTwoHeisenberg.TrialBound
public import CertifiedGaps.SpinTwoHeisenberg.TwistBound

/-!
# Conditional spin-2 Heisenberg gap

The energies are the two lowest eigenvalues of the periodic ring with multiplicity.
The hypotheses separate the three finite bounds from the representation of the
projected trace, its bulk limit and the contribution of the lowest two states.
-/

@[expose] public section

namespace CertifiedGaps.SpinTwoHeisenberg

open ProjectedCriterion

/-- The finite thermal spectrum can be supplied before the energy shift, using the
same Boltzmann representation as in the spin-one temperature lift. -/
theorem projected_of_spectra {a : ℝ} (space : Spatial (F a))
    (time : ∀ i, BoltzmannRep (projectedTrace (sites i)))
    (bulk : ∀ ε > (0 : ℝ), ∃ k, ∀ j ≥ k, edgeRate (rates (F a)) j ≤ ε) : Projected (F a) :=
  ⟨space, fun i ↦
    let ⟨w, hw, hs⟩ := ((time i).shift a (sites i)).moments (9 / 32)
    ⟨w, hw, fun j ↦ by
      simpa only [F, show beta (N j) = 9 / 32 * N j by unfold beta; ring] using
        hs (N j) (nPos j)⟩, bulk⟩

/-- Convert the separation of the last two sorted eigenvalues into the library gap predicate. -/
theorem gapGT_of_lt {L : ℕ} {c : ℝ} (h : c < E₁ L - E₀ L) : GapGT (spectrum L) c := by
  let e : Fin (Fintype.card (Config L)) ≃ Config L := Fintype.equivOfCardEq (Fintype.card_fin _)
  refine ⟨e (groundIndex L), fun σ hσ => ?_⟩
  have ne : e.symm σ ≠ groundIndex L := fun eq => hσ (e.symm_apply_eq.mp eq)
  change (hamiltonian_isHermitian L).eigenvalues₀ (e.symm (e (groundIndex L))) + c <
    (hamiltonian_isHermitian L).eigenvalues₀ (e.symm σ)
  rw [e.symm_apply_apply]
  exact (lt_sub_iff_add_lt'.mp h).trans_le (E₁_le_sorted_of_ne L _ ne)

/-- Paper V, Sections VII and VIII, applied to the four-trace expression of Section I.
Both excitation tests are strict, so the gap satisfies the library's strict inequality. -/
theorem gapFromTrials {a : ℝ}
    (bulk : 4.76124820 ≤ a)
    (trial32 : F kappa 256 32 ≤ 1.3588458) (trial72 : F kappa 256 72 ≤ 1.0717603)
    (laws : Projected (F a))
    (physical : ∀ L, Even L → 512 ≤ L → Weights (F a) a L (E₀ L) (E₁ L))
    (L : ℕ) (even : Even L) (size : 512 ≤ L) : GapGT (spectrum L) (1 / 100) :=
  let ⟨s32, s72⟩ := trialBounds bulk trial32 trial72
  gapGT_of_lt (projectedGap laws s72 s32 E₀ E₁ (fun l he hn =>
    (physical l he hn).detect (by exact_mod_cast (show 0 < l by omega))) L even size)

end CertifiedGaps.SpinTwoHeisenberg
