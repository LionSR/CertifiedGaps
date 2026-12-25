/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.SpinTwoHeisenberg.Hamiltonian
public import CertifiedGaps.SpinTwoHeisenberg.Symmetry
public import CertifiedGaps.SpinTwoHeisenberg.SzBridge

/-!
# Ordinary spin-two sectors

Use the same three twists and character table as the spin-one ring.
The cyclic twist is defined directly on the Cartesian labels.
-/

@[expose] public section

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

private theorem U_conjTranspose_mul_self : (Uᴴ)ᴴ * Uᴴ = 1 := by
  rw [conjTranspose_conjTranspose]
  exact mul_eq_one_comm.mp U_unitary

/-- The ordinary trace in the Cartesian basis. -/
theorem partitionFunction_one_eq {n : ℕ} (hn : n ≠ 1) (β : ℝ) :
    SingleSite.partitionFunction G 0 n (fun _ ↦ 1) β = gibbsTrace (hamiltonian n) β := by
  rw [SingleSite.partitionFunction, SingleSite.hamiltonian, Matrix.map_zero _ Complex.ofReal_zero,
    siteSum_zero, add_zero, twistedRingHamiltonian_self]
  exact (gibbsTrace_ringHamiltonian_conj Uᴴ U_conjTranspose_mul_self hn conj_exchange β).symm

/-- The half-turn trace in the Cartesian basis. -/
theorem partitionFunction_sz_eq {n : ℕ} (hn : n ≠ 1) (β : ℝ) :
    SingleSite.partitionFunction G 0 n spinTwoA4.sz β = gibbsTrace (twistedHamiltonian n) β := by
  rw [spinTwoA4_sz, SingleSite.partitionFunction, SingleSite.hamiltonian,
    Matrix.map_zero _ Complex.ofReal_zero, siteSum_zero, add_zero]
  exact (gibbsTrace_twistedRingHamiltonian_conj Uᴴ U_conjTranspose_mul_self hn conj_exchange
    conj_twistedExchange β).symm

/-- Replace the three traces of an `ion` sector representation by equal ones. For variable traces
the kernel compares the entries without unfolding a partition function. -/
private theorem sectorApprox_ion_congr {x y z x' y' z' : ℕ → ℝ} {ns : Finset ℕ}
    (h : SectorApprox SectorScheme.ion ![x, y, z] ns) (hx : ∀ n ∈ ns, x n = x' n)
    (hy : ∀ n ∈ ns, y n = y' n) (hz : ∀ n ∈ ns, z n = z' n) :
    SectorApprox SectorScheme.ion ![x', y', z'] ns := by
  refine h.congr fun g n hn ↦ ?_
  fin_cases g
  · exact hx n hn
  · exact hy n hn
  · exact hz n hn

/-- At fixed temperature the three traces admit simultaneous sector approximations
on any finite set of ring lengths at least two. -/
theorem exists_ion_approx {β : ℝ} (hβ : 0 ≤ β) (ns : Finset ℕ) (hns : ∀ n ∈ ns, 2 ≤ n) :
    SectorApprox SectorScheme.ion (traces β) ns := by
  have hL (n : ℕ) (hn : n ∈ ns) : n ≠ 1 := by
    have := hns n hn
    omega
  exact sectorApprox_ion_congr (spinTwoA4.sectorApprox_ion hβ ns hns)
    (fun n hn ↦ partitionFunction_one_eq (hL n hn) β)
    (fun n hn ↦ partitionFunction_sz_eq (hL n hn) β) fun _ _ ↦ rfl

end CertifiedGaps.SpinTwoHeisenberg

end
