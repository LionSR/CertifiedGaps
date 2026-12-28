/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.Certificate
import CertifiedGroundStates.EnergyMonotone
import CertifiedGaps.Heisenberg.Main

/-!
# The variational certificate on the spin-1 Heisenberg ring

`SpinOneHeisenberg.certificate` combines, for the periodic spin-1 Heisenberg chain
`H_L = ∑ⱼ Sⱼ · Sⱼ₊₁`,

* a gap `Δ` at the even length `L` (from the two-purity criterion),
* a lower bound `a` on the spectrum of a shorter even ring of `p` sites, which reflection
  positivity lifts to the lower bound `(L / p) a` at length `L`, and
* bounds on the energy and the energy variance of a trial vector `ψ` at length `L`.

It concludes a two-sided bound on the ground energy `E₀(L)` and a bound on the weight of `ψ`
outside the ground state. `lowerBound_of_certificate` restates the lower bound on `E₀(L)` as a
bound on the whole spectrum, the form in which it enters the next, longer ring.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

variable {p L : ℕ} {a Δ t e_lo e_hi V : ℝ} {ψ : (Fin L → Fin 3) → ℂ}

/-- A lower bound on the spectrum of the ring of `p` sites gives one on every longer even
ring. -/
theorem mul_le_spectrum (hp : 2 ≤ p) (hpL : p ≤ L) (hpe : Even p) (hLe : Even L)
    (ha : ∀ m, a ≤ spectrum p m) (m : Fin L → Fin 3) : (L : ℝ) / p * a ≤ spectrum L m :=
  CertifiedGroundStates.mul_le_spectrum (ι := fun L ↦ Fin L → Fin 3) hasSpatialMomentBounds (by
    omega) hp hpL
    hpe hLe ha m

/-- **Variational certificate on the spin-1 Heisenberg ring.** -/
theorem certificate (hp : 2 ≤ p) (hpL : p ≤ L) (hpe : Even p) (hLe : Even L) (hΔ : 0 < Δ)
    (hgap : GapGT (spectrum L) Δ) (ha : ∀ m, a ≤ spectrum p m) (hψ : 0 < nsq ψ)
    (hlo : e_lo * nsq ψ ≤ qform (hamiltonian L) ψ) (hhi : qform (hamiltonian L) ψ ≤ e_hi * nsq ψ)
    (hV : nsq (hamiltonian L *ᵥ ψ) * nsq ψ - qform (hamiltonian L) ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - (L : ℝ) / p * a ≤ t) (htΔ : t < Δ) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      e_lo - V / (Δ - t) ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ e_hi ∧
      nsq ψ - eigWeight (hamiltonian_isHermitian L) ψ m₀ ≤ V / (Δ * (Δ - t)) * nsq ψ :=
  CertifiedGroundStates.certificate (hamiltonian_isHermitian L) hψ hΔ hgap
    (mul_le_spectrum hp hpL hpe hLe ha) hlo hhi hV ht htΔ

/-- The certificate as a lower bound on the whole spectrum at length `L`. -/
theorem lowerBound_of_certificate (hp : 2 ≤ p) (hpL : p ≤ L) (hpe : Even p) (hLe : Even L)
    (hΔ : 0 < Δ) (hgap : GapGT (spectrum L) Δ) (ha : ∀ m, a ≤ spectrum p m) (hψ : 0 < nsq ψ)
    (hlo : e_lo * nsq ψ ≤ qform (hamiltonian L) ψ) (hhi : qform (hamiltonian L) ψ ≤ e_hi * nsq ψ)
    (hV : nsq (hamiltonian L *ᵥ ψ) * nsq ψ - qform (hamiltonian L) ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - (L : ℝ) / p * a ≤ t) (htΔ : t < Δ) (m : Fin L → Fin 3) :
    e_lo - V / (Δ - t) ≤ spectrum L m := by
  obtain ⟨m₀, hmin, hlow, -, -⟩ := certificate hp hpL hpe hLe hΔ hgap ha hψ hlo hhi hV ht htΔ
  exact hlow.trans (hmin m)

end CertifiedGroundStates.SpinOneHeisenberg
