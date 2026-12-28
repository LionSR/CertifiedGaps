/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOne

/-!
# Upper bounds on the ground energy per site from a longer ring

On a reflection-positive ring the ground energy per site `E₀(L)/L` is nondecreasing along even
lengths (`mul_le_spectrum`). Hence the energy of *one* trial vector on a long ring of `q` sites
bounds the ground energy per site of *every* shorter even ring from above
(`energy_density_upper`): `E₀(p)/p ≤ E₀(q)/q ≤ ⟨H⟩_ψ / q` for even `p ≤ q`.

Together with a lower bound at a short length this encloses `E₀(L)/L` for all even `L` in a
window; the upper end of the window costs only `log₂ q` matrix products for a matrix-product
state, so it can be astronomically large.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

/-- The spectrum has a lowest level. -/
theorem exists_ground (L : ℕ) : ∃ m₀, ∀ m, spectrum L m₀ ≤ spectrum L m :=
  Finite.exists_min (spectrum L)

/-- The variational principle: some eigenvalue lies below the energy of a trial vector. -/
theorem exists_spectrum_le {q : ℕ} {ψ : (Fin q → Fin 3) → ℂ} {u : ℝ} (hpos : 0 < nsq ψ)
    (hhi : qform (hamiltonian q) ψ ≤ u * nsq ψ) : ∃ m, spectrum q m ≤ u := by
  obtain ⟨m₀, hmin⟩ := exists_ground q
  refine ⟨m₀, ?_⟩
  have h := le_qform_of_le_eigenvalues (hamiltonian_isHermitian q) hmin ψ
  exact le_of_mul_le_mul_right (h.trans hhi) hpos

/-- **Energy per site of every shorter ring.** For even `p ≤ q` and a trial vector on the ring
of `q` sites with energy at most `u`, the ground energy of the ring of `p` sites is at most
`(p / q) u`. -/
theorem energy_density_upper {p q : ℕ} (hp : 2 ≤ p) (hpq : p ≤ q) (hpe : Even p) (hqe : Even q)
    {ψ : (Fin q → Fin 3) → ℂ} {u : ℝ} (hpos : 0 < nsq ψ)
    (hhi : qform (hamiltonian q) ψ ≤ u * nsq ψ) :
    ∃ m₀, (∀ m, spectrum p m₀ ≤ spectrum p m) ∧ spectrum p m₀ ≤ (p : ℝ) / q * u := by
  obtain ⟨m₀, hmin⟩ := exists_ground p
  obtain ⟨m, hm⟩ := exists_spectrum_le hpos hhi
  refine ⟨m₀, hmin, ?_⟩
  have h := (mul_le_spectrum hp hpq hpe hqe hmin m).trans hm
  have hp0 : (0 : ℝ) < p := by exact_mod_cast (by omega : 0 < p)
  have hq0 : (0 : ℝ) < q := by exact_mod_cast (by omega : 0 < q)
  rw [div_mul_eq_mul_div, div_le_iff₀ hp0] at h
  rw [div_mul_eq_mul_div, le_div_iff₀ hq0]
  linarith

end CertifiedGroundStates.SpinOneHeisenberg
