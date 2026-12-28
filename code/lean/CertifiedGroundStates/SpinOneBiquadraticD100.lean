/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOneBiquadratic
import CertifiedGroundStates.SpinOneWindow

/-!
# The biquadratic bond expectation in the ground state of every long even ring

`D100.Inputs.biquadratic_upper_decimal`: under the inputs of the bond-dimension-100 chain, the
energy per site of one trial vector on `2^40` sites, and the energy and variance of one trial
vector of `H_128 - (1/20000) B_128` (`results/spin1_umps_D100_biquadratic_M20000.json`), the
ground state `φ` of every even ring of `L ≥ 128` sites satisfies
`⟨φ, ∑_j (S_j · S_{j+1})² φ⟩ ≤ 2.3716 L`.

The bound is one-sided. The variational value of the same trial state is about `2.37057` per
bond, so the bound is within `10⁻³` of it.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

/-- **The biquadratic energy per bond is at most `2.3716` in the ground state of every even
ring of `L ≥ 128` sites.** -/
theorem D100.Inputs.biquadratic_upper_decimal {ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ}
    (h : D100.Inputs ψ) {φ : (Fin (2 ^ 40) → Fin 3) → ℂ} (hpos : 0 < nsq φ)
    (hφ : qform (hamiltonian (2 ^ 40)) φ ≤ (-1.401484033654) * (2 ^ 40 : ℕ) * nsq φ)
    {χ : (Fin 128 → Fin 3) → ℂ} (hχ : 0 < nsq χ)
    (hlo : (-179.4051285806 : ℝ) * nsq χ ≤ qform (perturbed (1 / 20000) 128) χ)
    (hhi : qform (perturbed (1 / 20000) 128) χ ≤ (-179.4051285805 : ℝ) * nsq χ)
    (hV : nsq (perturbed (1 / 20000) 128 *ᵥ χ) * nsq χ - qform (perturbed (1 / 20000) 128) χ ^ 2
      ≤ (0.00000064078395 : ℝ) * nsq χ ^ 2)
    {L : ℕ} (hL : 128 ≤ L) (hLe : Even L)
    (m₀ : Fin L → Fin 3) (hmin : ∀ m, spectrum L m₀ ≤ spectrum L m) :
    qform (biquadratic L) (levelVector L m₀) ≤ (2.3716 : ℝ) * L := by
  have hup : ∃ m, spectrum L m ≤ (-1.4014840336 : ℝ) * L := by
    obtain ⟨m, -, hm⟩ := energy_density_upper_all (q := 2 ^ 40) (by norm_num) hpos hφ
      (by omega : 2 ≤ L) hLe
    refine ⟨m, hm.trans ?_⟩
    have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
    have : (-1.401484033654 : ℝ) + 3 / ((2 ^ 40 : ℕ) : ℝ) ≤ -1.4014840336 := by norm_num
    exact mul_le_mul_of_nonneg_right this hL0
  have key := biquadratic_upper_of_seed (L₁ := 128) (lam := 1 / 20000)
    (u := -1.4014840336) (ℓ := -179.3899582340) (t := 0.0104296536)
    (e_lo := -179.4051285806) (e_hi := -179.4051285805) (V := 0.00000064078395)
    h.seed (by norm_num) (by decide) (by norm_num) h.lower_128 hχ hlo hhi hV
    (by norm_num) (by norm_num) hL hLe hup m₀ hmin
  refine key.trans ?_
  have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
  exact mul_le_mul_of_nonneg_right (by norm_num) hL0

end CertifiedGroundStates.SpinOneHeisenberg
