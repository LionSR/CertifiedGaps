/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Local.SpinTwo
public import CertifiedGaps.Ring.Hamiltonian

/-!
# Periodic spin-two Heisenberg chain

The gap uses the two lowest levels of the ordinary ring, counted with multiplicity.
The auxiliary trace in Paper V also uses the ring with a half turn at the seam.
-/

@[expose] public section

open Matrix NormedSpace

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

open SpinTwo

/-- A magnetic basis configuration has one spin-two label per site. -/
abbrev Config (L : ℕ) := Fin L → Fin 5

/-- The antiferromagnetic chain on a periodic ring of `L` sites with unit exchange. -/
def hamiltonian (L : ℕ) : Matrix (Config L) (Config L) ℂ :=
  ringHamiltonian exchange L

/-- Only the bond from site `L - 1` to site zero has a z twist. -/
def twistedHamiltonian (L : ℕ) : Matrix (Config L) (Config L) ℂ :=
  twistedRingHamiltonian exchange twistedBondZ L

/-- The ordinary ring is Hermitian. -/
theorem hamiltonian_isHermitian (L : ℕ) : (hamiltonian L).IsHermitian :=
  ringHamiltonian_isHermitian exchange_isHermitian L

/-- The z-twisted ring is Hermitian. -/
theorem twistedHamiltonian_isHermitian (L : ℕ) : (twistedHamiltonian L).IsHermitian :=
  twistedRingHamiltonian_isHermitian exchange_isHermitian twistedBondZ_isHermitian L

/-- The periodic spectrum with multiplicity, indexed by configurations. -/
def spectrum (L : ℕ) : Config L → ℝ :=
  (hamiltonian_isHermitian L).eigenvalues

/-- The ordinary Gibbs trace counts all eigenvalues with multiplicity. -/
theorem gibbsTrace_eq (L : ℕ) (t : ℝ) :
    gibbsTrace (hamiltonian L) t = ∑ σ, Real.exp (-(t * spectrum L σ)) :=
  gibbsTrace_eq_sum (hamiltonian_isHermitian L) t

/-! ### The two lowest energies

Mathlib's `eigenvalues₀` lists the roots of the characteristic polynomial in decreasing
order. We read off the last two entries. At length zero there is just one entry, so the
truncated subtraction in the second index returns zero as well.
-/

/-- Position of the smallest eigenvalue in the decreasing list. -/
def groundIndex (L : ℕ) : Fin (Fintype.card (Config L)) :=
  ⟨Fintype.card (Config L) - 1, Nat.sub_lt Fintype.card_pos Nat.one_pos⟩

/-- Position of the next eigenvalue, even when it equals the first. -/
def excitedIndex (L : ℕ) : Fin (Fintype.card (Config L)) :=
  ⟨Fintype.card (Config L) - 2, Nat.sub_lt Fintype.card_pos (Nat.succ_pos 1)⟩

/-- Lowest energy of the ordinary ring. -/
def E₀ (L : ℕ) : ℝ := (hamiltonian_isHermitian L).eigenvalues₀ (groundIndex L)

/-- Second energy of the ordinary ring, counted with multiplicity. -/
def E₁ (L : ℕ) : ℝ := (hamiltonian_isHermitian L).eigenvalues₀ (excitedIndex L)

/-- The lowest energy does not exceed the second. -/
theorem E₀_le_E₁ (L : ℕ) : E₀ L ≤ E₁ L :=
  (hamiltonian_isHermitian L).eigenvalues₀_antitone
    (show excitedIndex L ≤ groundIndex L from Nat.sub_le_sub_left (Nat.le_succ 1) _)

/-- Every periodic eigenvalue dominates the lowest energy. -/
theorem E₀_le_sorted (L : ℕ) (i : Fin (Fintype.card (Config L))) :
    E₀ L ≤ (hamiltonian_isHermitian L).eigenvalues₀ i :=
  (hamiltonian_isHermitian L).eigenvalues₀_antitone
    (show i ≤ groundIndex L from Nat.le_sub_one_of_lt i.isLt)

/-- The same bound in the configuration indexing used by the Gibbs trace. -/
theorem E₀_le_spectrum (L : ℕ) (σ : Config L) : E₀ L ≤ spectrum L σ :=
  E₀_le_sorted L _

/-- For nonempty rings the two positions are distinct, even if the energies coincide. -/
theorem excitedIndex_lt_groundIndex {L : ℕ} (hL : 0 < L) :
    excitedIndex L < groundIndex L :=
  letI : Nonempty (Fin L) := ⟨⟨0, hL⟩⟩
  Nat.sub_lt_sub_left (Fintype.one_lt_card (α := Config L)) (Nat.lt_succ_self 1)

/-- Removing one ground index leaves no energy below the second one. -/
theorem E₁_le_sorted_of_ne (L : ℕ) (i : Fin (Fintype.card (Config L)))
    (hi : i ≠ groundIndex L) :
    E₁ L ≤ (hamiltonian_isHermitian L).eigenvalues₀ i :=
  have h : i < groundIndex L :=
    lt_of_le_of_ne (show i ≤ groundIndex L from Nat.le_sub_one_of_lt i.isLt) hi
  (hamiltonian_isHermitian L).eigenvalues₀_antitone
    (show i ≤ excitedIndex L from Nat.le_sub_one_of_lt h)

/-! ### Projected trace -/

/-- The half turn acting on every site of the ring. -/
def globalHalfTurn (L : ℕ) : Matrix (Config L) (Config L) ℂ :=
  piTensor fun _ ↦ halfTurn

/-- Gibbs trace with a global z insertion, for either choice of closing bond. -/
def insertedTrace {L : ℕ} (H : Matrix (Config L) (Config L) ℂ) (t : ℝ) : ℝ :=
  (trace (globalHalfTurn L * exp ((-(t : ℂ)) • H))).re

/-- The unshifted four-trace expression `F₀(L,t)` of Paper V, Section I.
The two terms with the twisted Hamiltonian enter with opposite signs. -/
def projectedTrace (L : ℕ) (t : ℝ) : ℝ :=
  (gibbsTrace (hamiltonian L) t + 3 * insertedTrace (hamiltonian L) t +
    3 * gibbsTrace (twistedHamiltonian L) t - 3 * insertedTrace (twistedHamiltonian L) t) / 4


end CertifiedGaps.SpinTwoHeisenberg

end
