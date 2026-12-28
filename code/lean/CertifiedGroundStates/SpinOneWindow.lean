/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.RingSubadditive
import CertifiedGroundStates.SpinOneTrialD100

/-!
# The ground energy per site in a window of lengths

`D100.Inputs.energy_window`: under the inputs of the bond-dimension-100 chain and one more
trial vector `φ` on a ring of `q` sites with energy per site at most `u`, every even ring with
`1024 ≤ L ≤ q` has `-1.4014840488 L ≤ E₀(L) ≤ u L`. The lower bound is the variance bound at
1024 sites propagated upward by monotonicity; the upper bound is the energy at `q` sites
propagated downward by the same monotonicity.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

/-- **Energy per site, two-sided, for all even `1024 ≤ L ≤ q`.** -/
theorem D100.Inputs.energy_window {ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ} (h : D100.Inputs ψ)
    {q : ℕ} {φ : (Fin q → Fin 3) → ℂ} {u : ℝ} (hq : Even q) (hpos : 0 < nsq φ)
    (hφ : qform (hamiltonian q) φ ≤ u * q * nsq φ) {L : ℕ} (hL : 1024 ≤ L) (hLq : L ≤ q)
    (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      (-1.4014840488 : ℝ) * L ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ u * L := by
  obtain ⟨m₀, hmin, hup⟩ := energy_density_upper (by omega) hLq hLe hq hpos hφ
  refine ⟨m₀, hmin, h.energy_per_site_lower hL hLe m₀, hup.trans (le_of_eq ?_)⟩
  have hq0 : (q : ℝ) ≠ 0 := by exact_mod_cast (by omega : q ≠ 0)
  field_simp
/-- **Energy per site, two-sided, for every even `L ≥ 1024`.** With one more trial vector `φ`
on a ring of `q ≥ 2` sites with energy per site at most `u`:
`-1.4014840488 L ≤ E₀(L) ≤ (u + 3 / q) L`. The upper bound cuts a ring of `L q` sites into
`L` blocks of `q` sites (`energy_density_upper_all`); no relation between `L` and `q` is
needed. In particular the energy density of the infinite chain lies in
`[-1.4014840488, u + 3 / q]`. -/
theorem D100.Inputs.energy_density {ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ} (h : D100.Inputs ψ)
    {q : ℕ} {φ : (Fin q → Fin 3) → ℂ} {u : ℝ} (hq : 2 ≤ q) (hpos : 0 < nsq φ)
    (hφ : qform (hamiltonian q) φ ≤ u * q * nsq φ) {L : ℕ} (hL : 1024 ≤ L) (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      (-1.4014840488 : ℝ) * L ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ (u + 3 / q) * L := by
  obtain ⟨m₀, hmin, hup⟩ := energy_density_upper_all hq hpos hφ (by omega : 2 ≤ L) hLe
  exact ⟨m₀, hmin, h.energy_per_site_lower hL hLe m₀, hup⟩
/-- **The energy density of the spin-1 Heisenberg chain to eight digits.** Under the inputs of
the bond-dimension-100 chain and the energy per site of one trial vector on a ring of `2^40`
sites (`results/spin1_umps_D64_energy_density.json`), every even ring of `L ≥ 1024` sites has
`-1.4014840488 L ≤ E₀(L) ≤ -1.4014840336 L`. -/
theorem D100.Inputs.energy_density_decimal {ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ}
    (h : D100.Inputs ψ) {φ : (Fin (2 ^ 40) → Fin 3) → ℂ} (hpos : 0 < nsq φ)
    (hφ : qform (hamiltonian (2 ^ 40)) φ ≤ (-1.401484033654) * (2 ^ 40 : ℕ) * nsq φ) {L : ℕ}
    (hL : 1024 ≤ L) (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      (-1.4014840488 : ℝ) * L ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ (-1.4014840336 : ℝ) * L := by
  obtain ⟨m₀, hmin, hlo, hup⟩ := h.energy_density (by norm_num) hpos hφ hL hLe
  refine ⟨m₀, hmin, hlo, hup.trans ?_⟩
  have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
  have : (-1.401484033654 : ℝ) + 3 / ((2 ^ 40 : ℕ) : ℝ) ≤ -1.4014840336 := by norm_num
  exact mul_le_mul_of_nonneg_right this hL0

end CertifiedGroundStates.SpinOneHeisenberg
