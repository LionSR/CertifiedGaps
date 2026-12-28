/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.Certificate
import CertifiedGroundStates.EnergyMonotone
import CertifiedGroundStates.IsingRing
import CertifiedGroundStates.RingMPSKernel
import SeedKernel.Ising.Seed

/-!
# Ground-state certificates for the Ising ring from kernel checks

For the Ising ring `H_L = -∑ⱼ ZⱼZⱼ₊₁ - (1/4) ∑ⱼ Xⱼ - (1/20) ∑ⱼ Zⱼ` this file assembles a
certificate for a ring matrix-product state with integer entries in which every input is
proved in Lean:

* the gap `Δ_L > 0.392` for even `L ≥ 6` (`gapGT`), from `SeedKernel.Ising.ising_gap` (the
  spacetime bootstrap with its seed checked by the kernel) and a bound on the logarithm;
* a lower bound on the spectrum of a short ring from a Collatz–Wielandt vector
  (`CertifiedGroundStates.Ising.spectrum_ge_of_cwCheck`), carried to the ring of `L` sites by the
  monotonicity of the ground energy per site (`RPRing.mul_le_spectrum`);
* the norm, energy and energy variance of the state from the integer moments computed by the
  kernel (`trialBounds_of_check`).

`certified_of_bounds` combines them with the variational certificate
`CertifiedGroundStates.certificate`. The conclusion `Certified L ψ lower upper w` says: there is a
level
`m₀` that is separated from every other level by more than `0.392` (so it is the unique ground
level), `lower ≤ E₀ ≤ upper`, and the weight of `ψ` outside the ground state is at most
`w ‖ψ‖²`, with `ψ ≠ 0`.
-/

open Matrix Finset Real

namespace CertifiedGroundStates.Ising

open CertifiedGaps CertifiedGaps.Spectral ListMat

/-! ### The gap in decimal form -/

/-- `0.392 ≤ log 13480 / (97/4)`: `exp 9.506 = e⁹ · (e^{253/128000})²⁵⁶` with
`e < 2.7182818286` and `e^y < 1/(1 - y)`. -/
theorem gap_decimal_le : (0.392 : ℝ) ≤ log 13480 / (97 / 4) := by
  rw [le_div_iff₀ (by norm_num), le_log_iff_exp_le (by norm_num)]
  have hx : (0.392 : ℝ) * (97 / 4) = ((9 : ℕ) : ℝ) * 1 + ((256 : ℕ) : ℝ) * (253 / 128000) := by
    norm_num
  rw [hx, exp_add, exp_nat_mul, exp_nat_mul]
  have h1 : exp 1 ≤ 2.7182818286 := exp_one_lt_d9.le
  have h2 : exp (253 / 128000) ≤ 128000 / 127747 := by
    have := (exp_bound_div_one_sub_of_interval' (x := (253 : ℝ) / 128000) (by norm_num)
      (by norm_num)).le
    norm_num at this ⊢
    exact this
  calc exp 1 ^ 9 * exp (253 / 128000) ^ 256
      ≤ (2.7182818286 : ℝ) ^ 9 * (128000 / 127747) ^ 256 :=
        mul_le_mul (pow_le_pow_left₀ (exp_pos _).le h1 _) (pow_le_pow_left₀ (exp_pos _).le h2 _)
          (by positivity) (by positivity)
    _ ≤ 13480 := by norm_num

/-- **The gap of the Ising ring**, `g = 1/4`, `h = 1/20`: every even ring of `L ≥ 6` sites has
a nondegenerate ground level and gap `Δ_L > 0.392`. No hypothesis. -/
theorem gapGT {L : ℕ} (hL : 6 ≤ L) (hLe : Even L) : GapGT (model.spectrum L) 0.392 :=
  (SeedKernel.Ising.ising_gap hL hLe).mono gap_decimal_le

/-! ### Trial bounds and the certificate -/

/-- Decimal bounds on the energy and the energy variance of a vector on the ring of `L` sites:
`ψ ≠ 0`, `e_lo ≤ ⟨H⟩ ≤ e_hi`, `⟨H²⟩ - ⟨H⟩² ≤ V`. -/
structure TrialBounds (L : ℕ) (ψ : (Fin L → Fin 2) → ℂ) (e_lo e_hi V : ℝ) : Prop where
  pos : 0 < nsq ψ
  lo : e_lo * nsq ψ ≤ qform (model.hamiltonian L) ψ
  hi : qform (model.hamiltonian L) ψ ≤ e_hi * nsq ψ
  var : nsq (model.hamiltonian L *ᵥ ψ) * nsq ψ - qform (model.hamiltonian L) ψ ^ 2 ≤
    V * nsq ψ ^ 2

/-- The conclusion of a certificate at length `L`: the level `m₀` lies more than `0.392` below
every other level, `lower ≤ E₀ ≤ upper`, the weight of `ψ` outside the ground state is at most
`w ‖ψ‖²`, and `ψ ≠ 0`. -/
def Certified (L : ℕ) (ψ : (Fin L → Fin 2) → ℂ) (lower upper w : ℝ) : Prop :=
  ∃ m₀, (∀ m, m ≠ m₀ → model.spectrum L m₀ + 0.392 < model.spectrum L m) ∧
    lower ≤ model.spectrum L m₀ ∧ model.spectrum L m₀ ≤ upper ∧
    nsq ψ - eigWeight (model.hamiltonian_isHermitian L) ψ m₀ ≤ w * nsq ψ ∧ 0 < nsq ψ

/-- **The certificate on the Ising ring.** A lower bound `a` on the spectrum of the ring of `p`
sites, trial bounds for a vector `ψ` on `L` sites and the arithmetic conditions
`e_hi - (L/p) a ≤ t < 0.392` give `e_lo - V / (0.392 - t) ≤ E₀(L) ≤ e_hi` and the weight bound
`V / (0.392 (0.392 - t))`. -/
theorem certified_of_bounds {p L : ℕ} {a t e_lo e_hi V lower upper w : ℝ}
    {ψ : (Fin L → Fin 2) → ℂ} (hp : 2 ≤ p) (hpL : p ≤ L) (hpe : Even p) (hL : 6 ≤ L)
    (hLe : Even L) (ha : ∀ m, a ≤ model.spectrum p m) (hψ : TrialBounds L ψ e_lo e_hi V)
    (ht : e_hi - (L : ℝ) / p * a ≤ t) (htΔ : t < 0.392)
    (hb : lower ≤ e_lo - V / (0.392 - t)) (hu : e_hi ≤ upper)
    (hw : V / (0.392 * (0.392 - t)) ≤ w) : Certified L ψ lower upper w := by
  have hgap := gapGT hL hLe
  obtain ⟨m₀, hmin, hlow, hup, hwt⟩ := certificate (model.hamiltonian_isHermitian L) hψ.pos
    (by norm_num : (0 : ℝ) < 0.392) hgap (model.mul_le_spectrum hp hpL hpe hLe ha) hψ.lo hψ.hi
    hψ.var ht htΔ
  obtain ⟨m₁, hm₁⟩ := hgap
  have hm : m₀ = m₁ := by
    by_contra hne
    have h1 := hm₁ m₀ hne
    have h2 := hmin m₁
    change model.spectrum L m₀ ≤ model.spectrum L m₁ at h2
    linarith
  subst hm
  exact ⟨m₀, hm₁, hb.trans hlow, hup.trans hu,
    hwt.trans (mul_le_mul_of_nonneg_right hw hψ.pos.le), hψ.pos⟩

/-! ### Trial bounds from the integer moments -/

section Check

variable {χ : Type} [Fintype χ] [DecidableEq χ] (A : Fin 2 → Matrix χ χ ℤ) {n : ℕ}
  (e : χ × χ ≃ Fin n)

/-- The trial inequalities between the integer moments `(N, E, S)` of the ring state of `A`
for `20 H`: `0 < N`, `(elo/dE) N ≤ E/20 ≤ (ehi/dE) N` and
`(S/400) N - (E/20)² ≤ (Vn/dV) N²`, cleared of denominators. -/
def trialCheck (L : ℕ) (bits : List Bool) (elo ehi dE Vn dV : ℤ) : Bool :=
  match ringMomentsZ A bondZ e L bits with
  | (N, E, S) => decide (0 < N) && decide (elo * (20 * N) ≤ E * dE) &&
      decide (E * dE ≤ ehi * (20 * N)) && decide ((S * N - E * E) * dV ≤ Vn * (400 * (N * N)))

/-- **Trial bounds from the kernel check.** On `L = k + 4` sites, with `bits` the binary
digits of `L - 3` after the leading one, the Boolean `trialCheck` gives the energy and
variance bounds of the ring state of the integer tensor `A` for the Ising Hamiltonian. -/
theorem trialBounds_of_check (k : ℕ) (bits : List Bool) (hbits : expOf bits = k + 1)
    {elo ehi dE Vn dV : ℤ} (hdE : 0 < dE) (hdV : 0 < dV)
    (h : trialCheck A e (k + 4) bits elo ehi dE Vn dV = true) :
    TrialBounds (k + 4) (ringMPS (realTensor A) (k + 4)) ((elo : ℝ) / dE) ((ehi : ℝ) / dE)
      ((Vn : ℝ) / dV) := by
  obtain ⟨h0, h1, h2⟩ := ringMPS_momentsZ A bondZ e k bits hbits
  rcases hM : ringMomentsZ A bondZ e (k + 4) bits with ⟨N, E, S⟩
  rw [hM] at h0 h1 h2
  simp only [trialCheck, hM, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨hN, hlo⟩, hhi⟩, hvar⟩ := h
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hlor : (elo : ℝ) * (20 * N) ≤ E * dE := by exact_mod_cast hlo
  have hhir : (E : ℝ) * dE ≤ ehi * (20 * N) := by exact_mod_cast hhi
  have hvarr : ((S : ℝ) * N - E * E) * dV ≤ Vn * (400 * (N * N)) := by exact_mod_cast hvar
  have hdEr : (0 : ℝ) < dE := by exact_mod_cast hdE
  have hdVr : (0 : ℝ) < dV := by exact_mod_cast hdV
  have hL : 2 ≤ k + 4 := by omega
  set ψ := ringMPS (realTensor A) (k + 4) with hψ
  have hq : qform (model.hamiltonian (k + 4)) ψ = (E : ℝ) / 20 := by
    rw [hamiltonian_eq_smul hL]
    refine (qform_smul_left (𝕜 := ℂ) (1 / 20) (ringHamiltonian bondC (k + 4)) ψ).trans ?_
    change 1 / 20 * qform (ringHamiltonian (complexBond bondZ) (k + 4)) ψ = _
    rw [h1]
    ring
  have hs : nsq (model.hamiltonian (k + 4) *ᵥ ψ) = (S : ℝ) / 400 := by
    rw [hamiltonian_eq_smul hL, smul_mulVec, nsq_smul]
    change _ * nsq (ringHamiltonian (complexBond bondZ) (k + 4) *ᵥ ψ) = _
    rw [h2, Complex.norm_real]
    norm_num
    ring
  refine ⟨by rw [h0]; exact hNr, ?_, ?_, ?_⟩
  · rw [hq, h0, div_mul_eq_mul_div, div_le_div_iff₀ hdEr (by norm_num)]
    linarith
  · rw [hq, h0, div_mul_eq_mul_div, div_le_div_iff₀ (by norm_num) hdEr]
    linarith
  · rw [hq, hs, h0]
    have e1 : (S : ℝ) / 400 * N - (E / 20) ^ 2 = (S * N - E * E) / 400 := by ring
    have e2 : (Vn : ℝ) / dV * (N : ℝ) ^ 2 = Vn * (N * N) / dV := by ring
    rw [e1, e2, div_le_div_iff₀ (by norm_num) hdVr]
    linarith

end Check

end CertifiedGroundStates.Ising
