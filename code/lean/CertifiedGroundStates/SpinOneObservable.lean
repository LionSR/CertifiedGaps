/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.Observable
import CertifiedGroundStates.SpinOneTrial

/-!
# Ground-state expectation values from a certificate

A certificate `Certified L ψ lower upper w` bounds the weight of `ψ` outside the ground state of
the spin-1 Heisenberg ring by `w ‖ψ‖²`. Hence every observable `O` with `‖O x‖ ≤ ‖x‖` has
ground-state expectation within `2 √w + 2 w` of its expectation in `ψ`
(`Certified.ground_expectation`). With an enclosure of `⟨ψ, O ψ⟩ / ‖ψ‖²` computed for a
matrix-product state, this is an enclosure of the expectation in the true ground state.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

/-- The unit eigenvector of level `m₀` of the ring of `L` sites. -/
noncomputable def levelVector (L : ℕ) (m₀ : Fin L → Fin 3) : (Fin L → Fin 3) → ℂ :=
  eigU (hamiltonian_isHermitian L) *ᵥ Pi.single m₀ 1

variable {L : ℕ} {ψ : (Fin L → Fin 3) → ℂ} {lower upper w s : ℝ}

/-- **Ground-state expectation values.** From a certificate with weight bound `w ≤ s²`: there is
a lowest level `m₀` such that every observable `O` with `‖O x‖ ≤ ‖x‖` and
`lo ≤ ⟨ψ, O ψ⟩ / ‖ψ‖² ≤ hi` has expectation in `[lo - (2 s + 2 w), hi + (2 s + 2 w)]` in the
eigenvector of level `m₀`. -/
theorem Certified.ground_expectation (h : Certified L ψ lower upper w) (hψ : 0 < nsq ψ)
    (hs0 : 0 ≤ s) (hs : w ≤ s ^ 2) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      ∀ (O : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ) (lo hi : ℝ),
        (∀ x, nsq (O *ᵥ x) ≤ nsq x) → lo * nsq ψ ≤ qform O ψ → qform O ψ ≤ hi * nsq ψ →
        lo - (2 * s + 2 * w) ≤ qform O (levelVector L m₀) ∧
          qform O (levelVector L m₀) ≤ hi + (2 * s + 2 * w) := by
  obtain ⟨m₀, hmin, -, -, hw⟩ := h
  refine ⟨m₀, hmin, fun O lo hi hO hlo hhi ↦ ?_⟩
  have hb := observable_bound (hamiltonian_isHermitian L) (O := O) (c := 1) hψ hw zero_le_one
    (fun x ↦ by simpa using hO x)
  have hsq : Real.sqrt w ≤ s := by
    calc Real.sqrt w ≤ Real.sqrt (s ^ 2) := Real.sqrt_le_sqrt hs
      _ = s := Real.sqrt_sq hs0
  have h1 : lo ≤ qform O ψ / nsq ψ := (le_div_iff₀ hψ).2 hlo
  have h2 : qform O ψ / nsq ψ ≤ hi := (div_le_iff₀ hψ).2 hhi
  rw [abs_le] at hb
  unfold levelVector
  constructor <;> linarith [hb.1, hb.2]

end CertifiedGroundStates.SpinOneHeisenberg
