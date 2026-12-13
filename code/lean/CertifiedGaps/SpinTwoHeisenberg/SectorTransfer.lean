/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
import CertifiedGaps.SpinTwoHeisenberg.Hamiltonian
import CertifiedGaps.SpinTwoHeisenberg.Symmetry
import CertifiedGaps.SpinTwoHeisenberg.SzBridge

/-!
# Ordinary spin-two sectors

Use the same three twists and character table as the spin-one ring.
The cyclic twist is defined directly on the Cartesian labels.
-/

open Matrix

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

open SpinTwo

/-- The order-three seam cyclically permutes the three Cartesian generators. -/
def cTwistedPartitionFunction (L : ℕ) (β : ℝ) : ℝ :=
  SingleSite.twistPartitionFunction G 0 L (fun _ ↦ 1) spinTwoA4.cycle.perm β

/-- Ordinary, half-turn and cyclic traces in the order of the `ion` character table. -/
def traces (β : ℝ) : Fin 3 → ℕ → ℝ :=
  ![fun n ↦ gibbsTrace (hamiltonian n) β, fun n ↦ gibbsTrace (twistedHamiltonian n) β,
    fun n ↦ cTwistedPartitionFunction n β]

/-- At fixed temperature the three traces admit simultaneous sector approximations
on any finite set of ring lengths at least two. -/
theorem exists_ion_approx {β : ℝ} (hβ : 0 ≤ β) (ns : Finset ℕ) (hns : ∀ n ∈ ns, 2 ≤ n) :
    SectorApprox SectorScheme.ion (traces β) ns := by
  refine (spinTwoA4.sectorApprox_ion hβ ns hns).congr fun g n hn ↦ ?_
  have hL : n ≠ 1 := by
    have := hns n hn
    omega
  have hU : (Uᴴ)ᴴ * Uᴴ = 1 := by
    rw [conjTranspose_conjTranspose]
    exact mul_eq_one_comm.mp U_unitary
  fin_cases g
  · change SingleSite.partitionFunction G 0 n (fun _ ↦ 1) β = gibbsTrace (hamiltonian n) β
    rw [SingleSite.partitionFunction, SingleSite.hamiltonian, Matrix.map_zero _ Complex.ofReal_zero,
      siteSum_zero, add_zero, twistedRingHamiltonian_self]
    exact (gibbsTrace_ringHamiltonian_conj Uᴴ hU hL conj_exchange β).symm
  · change SingleSite.partitionFunction G 0 n spinTwoA4.sz β =
      gibbsTrace (twistedHamiltonian n) β
    rw [spinTwoA4_sz, SingleSite.partitionFunction, SingleSite.hamiltonian,
      Matrix.map_zero _ Complex.ofReal_zero, siteSum_zero, add_zero]
    exact (gibbsTrace_twistedRingHamiltonian_conj Uᴴ hU hL conj_exchange
      conj_twistedExchange β).symm
  · rfl

end CertifiedGaps.SpinTwoHeisenberg

end
