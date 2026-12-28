/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.IsingGroundState
import CertifiedGroundStates.SpinOneBiquadraticD100

/-!
# Main results: variational states with certified errors

Read this file first. It restates the results of the library with one definition and one
hypothesis structure; the proofs only call the other files.

**The idea.** A variational state `ψ` has energy `E` and variance `σ²`. If the Hamiltonian has a
proved gap `Δ`, and a coarse bound `ℓ ≤ E₀` with `E - ℓ ≤ t < Δ` is known, then

  `E - σ² / (Δ - t) ≤ E₀ ≤ E`   and   `weight of ψ outside the ground state ≤ σ² / (Δ (Δ - t))`.

**The results.**

| theorem | statement | hypotheses |
|---|---|---|
| `energy_and_weight_of_gap` | the two bounds above, for any Hermitian matrix | gap, coarse bound |
| `ising_64`, `ising_1024`, `ising_65536` | explicit state = ground state up to weight `9.2e-4` | **none** |
| `spinOne_56`, `spinOne_1024` | the same for the spin-1 ring, weight `6.9e-5` | `SpinOneInputs` |
| `spinOne_energy_density` | `E₀(L) / L` to eight digits, every even `L ≥ 1024` | `SpinOneInputs` |
| `spinOne_string_order` | string order `≥ 0.357`, spins `≤ 0.017`, `L = 1024` | `SpinOneInputs` |
| `spinOne_biquadratic` | `⟨(S·S)²⟩` per bond `≤ 2.3716`, every even `L ≥ 128` | `SpinOneInputs` |

**What is assumed.** The Ising theorems assume nothing: the Lean kernel checks every number. The
spin-1 theorems assume `SpinOneInputs`, a list of inequalities certified by computer outside
Lean. No item of that list mentions the ground state of a long ring.

**Vocabulary.** `nsq ψ = ‖ψ‖²`; `qform O ψ = ⟨ψ, O ψ⟩`; `spectrum L m` is the eigenvalue of the ring
of `L` sites with label `m` (a label, not an energy order); `GapGT e Δ` says that `e` has a
unique lowest level and that every other level is more than `Δ` above it.
-/

open Matrix

namespace CertifiedGroundStates.MainResults

open CertifiedGaps CertifiedGaps.Spectral

/-! ### The definition -/

/-- **`ψ` is the ground state up to a certified error.** The Hermitian matrix `H` has a unique
lowest level `m₀`, more than `gap` below every other level; its energy lies in `[lower, upper]`;
and `ψ` is a nonzero vector whose part orthogonal to the ground state carries at most the
fraction `w` of its norm squared. -/
def IsGroundStateUpTo {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ}
    (hH : H.IsHermitian) (ψ : n → ℂ) (gap lower upper w : ℝ) : Prop :=
  0 < nsq ψ ∧ ∃ m₀,
    (∀ m, m ≠ m₀ → hH.eigenvalues m₀ + gap < hH.eigenvalues m) ∧
    lower ≤ hH.eigenvalues m₀ ∧ hH.eigenvalues m₀ ≤ upper ∧
    nsq ψ - eigWeight hH ψ m₀ ≤ w * nsq ψ

/-! ### The general statement -/

/-- **A gap turns energy and variance into error bars.** For a unit vector `ψ` with energy
`E = ⟨ψ, H ψ⟩` and variance `σ² = ‖H ψ‖² - E²`, a gap `Δ`, and a coarse bound `ℓ` on the spectrum
with `E - ℓ ≤ t < Δ`. -/
theorem energy_and_weight_of_gap {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ}
    (hH : H.IsHermitian) {ψ : n → ℂ} {Δ ℓ t E σsq : ℝ} (hψ : nsq ψ = 1)
    (hE : E = qform H ψ) (hσ : σsq = nsq (H *ᵥ ψ) - E ^ 2)
    (hΔ : 0 < Δ) (hgap : GapGT hH.eigenvalues Δ)
    (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m) (ht : E - ℓ ≤ t) (htΔ : t < Δ) :
    IsGroundStateUpTo hH ψ Δ (E - σsq / (Δ - t)) E (σsq / (Δ * (Δ - t))) := by
  subst hE hσ
  obtain ⟨m₀, hm₀⟩ := hgap
  obtain ⟨m₁, hmin, h1, h2, h3⟩ := exists_certificate_of_gapGT hH hψ hΔ ⟨m₀, hm₀⟩ hℓ ht htΔ
  obtain rfl : m₁ = m₀ := by
    by_contra h
    linarith [hm₀ m₁ h, hmin m₀]
  exact ⟨by rw [hψ]; exact one_pos, m₁, hm₀, h1, h2, by rwa [hψ, mul_one]⟩

/-! ### Ising ring: no hypotheses

`H_L = -∑ⱼ Zⱼ Zⱼ₊₁ - (1/4) ∑ⱼ Xⱼ - (1/20) ∑ⱼ Zⱼ`. The state is the matrix-product state with
amplitudes `Tr (A (s 0) ⋯ A (s (L - 1)))`, where `A = Ising.tensor` consists of the eight integers
`Ising.tensorZ`. -/

section Ising

open CertifiedGroundStates.Ising

/-- **64 sites.** -/
theorem ising_64 : IsGroundStateUpTo (model.hamiltonian_isHermitian 64) (ringMPS tensor 64)
    0.392 (-68.178931564) (-68.178931213) 0.0000008923 := by
  obtain ⟨m₀, h1, h2, h3, h4, h5⟩ := ground_state_64
  exact ⟨h5, m₀, h1, h2, h3, h4⟩

/-- **1024 sites.** -/
theorem ising_1024 : IsGroundStateUpTo (model.hamiltonian_isHermitian 1024)
    (ringMPS tensor 1024) 0.392 (-1090.862905011) (-1090.862899413) 0.00001428 := by
  obtain ⟨m₀, h1, h2, h3, h4, h5⟩ := ground_state_1024
  exact ⟨h5, m₀, h1, h2, h3, h4⟩

/-- **65536 sites.** -/
theorem ising_65536 : IsGroundStateUpTo (model.hamiltonian_isHermitian 65536)
    (ringMPS tensor 65536) 0.392 (-69815.225920708) (-69815.225562487) 0.0009139 := by
  obtain ⟨m₀, h1, h2, h3, h4, h5⟩ := ground_state_65536
  exact ⟨h5, m₀, h1, h2, h3, h4⟩

end Ising

/-! ### Spin-1 Heisenberg ring: conditional on certified numbers

`H_L = ∑ⱼ Sⱼ · Sⱼ₊₁`. -/

open CertifiedGaps.SpinOneHeisenberg CertifiedGroundStates.SpinOneHeisenberg

/-- **Everything the spin-1 theorems assume.** `φ L` is the trial vector on `L` sites in the `S^z`
basis, `η` a trial vector on `2^40` sites, `χ` a trial vector on 128 sites. The computations
behind each item are listed in `code/rigorous-rg/README.md`. -/
structure SpinOneInputs (φ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ) (η : (Fin (2 ^ 40) → Fin 3) → ℂ)
    (χ : (Fin 128 → Fin 3) → ℂ) : Prop where
  /-- The two purity bounds at 56 sites (which give the gap `3/20`), the energy bound
  `-22.446808 ≤ E₀(16)`, and for `L = 56, 64, …, 1024` the energy and variance of `φ L` and, from
  64 sites on, its string order and spin correlation at distance `L / 2`. -/
  chain : D100.SzInputs φ
  /-- `η` is nonzero. -/
  long_pos : 0 < nsq η
  /-- `η` has energy at most `-1.401484033654` per site. -/
  long_energy : qform (hamiltonian (2 ^ 40)) η ≤ (-1.401484033654) * (2 ^ 40 : ℕ) * nsq η
  /-- `χ` is nonzero. -/
  pert_pos : 0 < nsq χ
  /-- Lower bound on the energy of `χ` for `H - (1/20000) ∑ⱼ (Sⱼ · Sⱼ₊₁)²`. -/
  pert_lo : (-179.4051285806 : ℝ) * nsq χ ≤ qform (perturbed (1 / 20000) 128) χ
  /-- Upper bound on the same energy. -/
  pert_hi : qform (perturbed (1 / 20000) 128) χ ≤ (-179.4051285805 : ℝ) * nsq χ
  /-- Upper bound on the variance of `χ` for the same Hamiltonian. -/
  pert_var : nsq (perturbed (1 / 20000) 128 *ᵥ χ) * nsq χ -
    qform (perturbed (1 / 20000) 128) χ ^ 2 ≤ (0.00000064078395 : ℝ) * nsq χ ^ 2

variable {φ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ} {η : (Fin (2 ^ 40) → Fin 3) → ℂ}
  {χ : (Fin 128 → Fin 3) → ℂ}

/-- A certificate of the chain, with the gap `3/20` attached to the same level. -/
theorem isGroundStateUpTo_of_certified {L : ℕ} {ψ : (Fin L → Fin 3) → ℂ} {lower upper w : ℝ}
    (hseed : Seed56) (hL : 56 ≤ L) (hLe : Even L) (hψ : 0 < nsq ψ)
    (h : Certified L ψ lower upper w) :
    IsGroundStateUpTo (hamiltonian_isHermitian L) ψ (3 / 20) lower upper w := by
  obtain ⟨m₀, hm₀⟩ := gapGT_three_twentieths hseed hL hLe
  obtain ⟨m₁, hmin, h1, h2, h3⟩ := h
  obtain rfl : m₁ = m₀ := by
    by_contra hne
    linarith [hm₀ m₁ hne, hmin m₀]
  exact ⟨hψ, m₁, hm₀, h1, h2, h3⟩

/-- **56 sites.** `szFrame` changes from the `S^z` basis to the basis of `hamiltonian`. -/
theorem spinOne_56 (h : SpinOneInputs φ η χ) :
    IsGroundStateUpTo (hamiltonian_isHermitian 56) (szFrame 56 *ᵥ φ 56)
      (3 / 20) (-78.4831223340) (-78.4831217759) 0.0000037195 :=
  isGroundStateUpTo_of_certified h.chain.chain.seed le_rfl (by decide) h.chain.chain.trial56.pos
    h.chain.chain.certified_56

/-- **1024 sites.** -/
theorem spinOne_1024 (h : SpinOneInputs φ η χ) :
    IsGroundStateUpTo (hamiltonian_isHermitian 1024) (szFrame 1024 *ᵥ φ 1024)
      (3 / 20) (-1435.1196658712) (-1435.1196556527) 0.0000681249 :=
  isGroundStateUpTo_of_certified h.chain.chain.seed (by norm_num) (by decide)
    h.chain.chain.trial1024.pos h.chain.chain.certified_1024

/-- **Energy per site at every long length.** For every even `L ≥ 1024` the ground energy lies
between `-1.4014840488 L` and `-1.4014840336 L`. -/
theorem spinOne_energy_density (h : SpinOneInputs φ η χ) {L : ℕ} (hL : 1024 ≤ L)
    (hLe : Even L) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      (-1.4014840488 : ℝ) * L ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ (-1.4014840336 : ℝ) * L :=
  h.chain.chain.energy_density_decimal h.long_pos h.long_energy hL hLe

/-- **Hidden order in the true ground state, 1024 sites.** In the ground state `groundZ 1024 m₀`
the string order `-⟨S^z_0 exp(iπ ∑_{0<k<512} S^z_k) S^z_512⟩` is at least `0.357`, while the spin
correlation `⟨S^z_0 S^z_512⟩` is at most `0.017` in absolute value. -/
theorem spinOne_string_order (h : SpinOneInputs φ η χ) :
    ∃ m₀, (∀ m, spectrum 1024 m₀ ≤ spectrum 1024 m) ∧
      (0.357 : ℝ) ≤ qform (stringOp (L := 1024) ⟨0, by norm_num⟩ ⟨512, by norm_num⟩)
        (groundZ 1024 m₀) ∧
      |qform (zzOp (L := 1024) ⟨0, by norm_num⟩ ⟨512, by norm_num⟩) (groundZ 1024 m₀)| ≤
        0.017 := by
  obtain ⟨m₀, hmin, h1, -, h3, h4⟩ := h.chain.string_order_1024
  exact ⟨m₀, hmin, by linarith, abs_le.2 ⟨by linarith, by linarith⟩⟩

/-- **A bond average at every length.** In the ground state `levelVector L m₀` of every even ring
of `L ≥ 128` sites, `∑ⱼ (Sⱼ · Sⱼ₊₁)²` has expectation at most `2.3716 L`. Upper bound only. -/
theorem spinOne_biquadratic (h : SpinOneInputs φ η χ) {L : ℕ} (hL : 128 ≤ L) (hLe : Even L)
    {m₀ : Fin L → Fin 3} (hmin : ∀ m, spectrum L m₀ ≤ spectrum L m) :
    qform (biquadratic L) (levelVector L m₀) ≤ (2.3716 : ℝ) * L :=
  h.chain.chain.biquadratic_upper_decimal h.long_pos h.long_energy h.pert_pos h.pert_lo h.pert_hi
    h.pert_var hL hLe m₀ hmin

/-! ### Axioms

The build fails if one of these theorems uses `sorry`, `native_decide`, or an extra axiom. -/

/-- info: 'CertifiedGroundStates.MainResults.energy_and_weight_of_gap' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms energy_and_weight_of_gap

/-- info: 'CertifiedGroundStates.MainResults.ising_64' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms ising_64

/-- info: 'CertifiedGroundStates.MainResults.ising_1024' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms ising_1024

/-- info: 'CertifiedGroundStates.MainResults.ising_65536' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms ising_65536

/-- info: 'CertifiedGroundStates.MainResults.spinOne_56' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms spinOne_56

/-- info: 'CertifiedGroundStates.MainResults.spinOne_1024' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms spinOne_1024

/-- info: 'CertifiedGroundStates.MainResults.spinOne_energy_density' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms spinOne_energy_density

/-- info: 'CertifiedGroundStates.MainResults.spinOne_string_order' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms spinOne_string_order

/-- info: 'CertifiedGroundStates.MainResults.spinOne_biquadratic' depends on axioms:
[propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms spinOne_biquadratic

end CertifiedGroundStates.MainResults
