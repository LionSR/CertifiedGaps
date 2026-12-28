/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.IsingMPS

/-!
# A matrix-product ground-state theorem for the Ising ring, checked by the kernel

For the Ising ring `H_L = -∑ⱼ ZⱼZⱼ₊₁ - (1/4) ∑ⱼ Xⱼ - (1/20) ∑ⱼ Zⱼ` on `L` sites and the
translation-invariant ring matrix-product state `ψ_L = ringMPS tensor L` of bond dimension 2
with the integer tensor `tensorZ`, the theorems `ground_state_L` state, with no hypothesis:
there is a level `m₀` more than `0.392` below every other level, `lower ≤ E₀(L) ≤ upper`,
and the weight of `ψ_L` outside the ground state is at most `w ‖ψ_L‖²`.

Inputs, all proved in Lean:

* the gap, `CertifiedGroundStates.Ising.gapGT` (spacetime bootstrap, seed checked by the kernel);
* the lower bound `spectrum6_ge` on the ring of 6 sites, from the Collatz–Wielandt vector
  `cwVector6` and the kernel check `cw6`;
* the trial bounds `trial_L`, from the integer moments of `ψ_L` evaluated by the kernel
  (`CertifiedGroundStates.Ising.trialBounds_of_check`).

This file is written by `code/rigorous-rg/scripts/ising_ground_state_lean.jl`, which
chooses the constants; Lean rechecks every one of them (`decide +kernel` for the integer checks,
`norm_num` for the decimal arithmetic). No `native_decide`.
-/

open Matrix

namespace CertifiedGroundStates.Ising

open CertifiedGaps CertifiedGaps.Spectral ListMat

/-- The integer tensor of the trial state: `tensorZ 0` for spin up (`Z = 1`), `tensorZ 1` for
spin down. -/
def tensorZ : Fin 2 → Matrix (Fin 2) (Fin 2) ℤ :=
  ![!![62865, 65669; 94331, 100000],
    !![-31942, 26837; -75164, 60345]]

/-- The tensor with real entries; the trial state on `L` sites is `ringMPS tensor L`, with
amplitudes `Tr (tensor (s 0) * ⋯ * tensor (s (L - 1)))`. -/
def tensor : Fin 2 → Matrix (Fin 2) (Fin 2) ℝ := realTensor tensorZ

/-! ### The ring of 6 sites -/

/-- A positive integer vector on the 64 configurations of the ring of 6 sites, close to the
ground state (entry `s` at the configuration whose spin at site `j` is bit `j` of `s`). -/
def cwVector6 : List ℤ := [
  1000000000000000000, 61183204564804899, 61183204564804899, 7304893780126125, 61183204564804899,
  3755718081964112, 7304893780126125, 1068910462570233, 61183204564804899, 3743638263532456,
  3755718081964112, 449803157105197, 7304893780126125, 449803157105197, 1068910462570233,
  172722881358749, 61183204564804899, 3755718081964112, 3743638263532456, 449803157105197,
  3755718081964112, 231348388211722, 449803157105197, 66704756231515, 7304893780126125,
  449803157105197, 449803157105197, 54909444129959, 1068910462570233, 66704756231515,
  172722881358749, 32950954431146, 61183204564804899, 7304893780126125, 3755718081964112,
  1068910462570233, 3743638263532456, 449803157105197, 449803157105197, 172722881358749,
  3755718081964112, 449803157105197, 231348388211722, 66704756231515, 449803157105197,
  54909444129959, 66704756231515, 32950954431146, 7304893780126125, 1068910462570233,
  449803157105197, 172722881358749, 449803157105197, 66704756231515, 54909444129959,
  32950954431146, 1068910462570233, 172722881358749, 66704756231515, 32950954431146,
  172722881358749, 32950954431146, 32950954431146, 71448730363545]

/-- The entrywise inequality `a v ≤ H v`, `a = -6.391774806848`, checked by the kernel. -/
theorem cw6 : cwCheck 6 cwVector6 (-127835496136960) 1000000000000 = true := by
  decide +kernel

/-- Every eigenvalue of the ring of 6 sites is at least `-6.391774806848`. -/
theorem spectrum6_ge (m : Fin 6 → Fin 2) : ((-6.391774806848) : ℝ) ≤ model.spectrum 6 m := by
  have h := spectrum_ge_of_cwCheck (by norm_num) cw6 m
  refine le_trans (le_of_eq ?_) h
  norm_num

/-! ### 64 sites -/

/-- Energy and variance of the trial state on 64 sites, from the integer moments evaluated
by the kernel: `-68.178931214 ≤ ⟨H⟩ ≤ -68.178931213`,
`⟨H²⟩ - ⟨H⟩² ≤ 0.0000001371`. -/
theorem trial_64 : TrialBounds 64 (ringMPS tensor 64) (-68.178931214) (-68.178931213)
    0.0000001371 := by
  have hc : trialCheck tensorZ finProdFinEquiv (60 + 4)
      [true, true, true, false, true]
      (-68178931214) (-68178931213) 1000000000 1371
      10000000000 = true := by
    decide +kernel
  have h : TrialBounds 64 (ringMPS tensor 64)
      (((-68178931214 : ℤ) : ℝ) / (1000000000 : ℤ))
      (((-68178931213 : ℤ) : ℝ) / (1000000000 : ℤ)) (((1371 : ℤ) : ℝ) / (10000000000 : ℤ)) :=
    trialBounds_of_check tensorZ finProdFinEquiv 60 _ (by decide +kernel) (by norm_num)
      (by norm_num) hc
  convert h using 1 <;> norm_num

/-- **64 sites.** `-68.178931564 ≤ E₀(64) ≤ -68.178931213`,
and the weight of the trial state outside the ground state is at most `0.0000008923`. -/
theorem certified_64 : Certified 64 (ringMPS tensor 64) (-68.178931564)
    (-68.178931213) 0.0000008923 :=
  certified_of_bounds (p := 6) (t := 0.0000000601) (by norm_num) (by norm_num) (by decide)
    (by norm_num) (by decide) spectrum6_ge trial_64 (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-- **The ground state of the Ising ring of 64 sites**, written out: the level `m₀` lies
more than `0.392` below every other level,
`-68.178931564 ≤ E₀ ≤ -68.178931213`,
and the matrix-product state `ψ = ringMPS tensor 64` is nonzero with weight at most
`0.0000008923 ‖ψ‖²` outside the ground state (`eigWeight … ψ m₀ = |⟨φ₀, ψ⟩|²` for the unit
eigenvector `φ₀` of the level `m₀`). -/
theorem ground_state_64 :
    ∃ m₀ : Fin 64 → Fin 2,
      (∀ m, m ≠ m₀ → (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 64 m₀ + 0.392 <
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 64 m) ∧
      (-68.178931564) ≤
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 64 m₀ ∧
      (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 64 m₀ ≤
        (-68.178931213) ∧
      nsq (ringMPS tensor 64) -
          eigWeight ((IsingLongitudinal.model (1 / 4) (1 / 20)).hamiltonian_isHermitian 64)
            (ringMPS tensor 64) m₀ ≤
        0.0000008923 * nsq (ringMPS tensor 64) ∧
      0 < nsq (ringMPS tensor 64) :=
  certified_64

/-! ### 1024 sites -/

/-- Energy and variance of the trial state on 1024 sites, from the integer moments evaluated
by the kernel: `-1090.862899414 ≤ ⟨H⟩ ≤ -1090.862899413`,
`⟨H²⟩ - ⟨H⟩² ≤ 0.000002194`. -/
theorem trial_1024 : TrialBounds 1024 (ringMPS tensor 1024) (-1090.862899414) (-1090.862899413)
    0.000002194 := by
  have hc : trialCheck tensorZ finProdFinEquiv (1020 + 4)
      [true, true, true, true, true, true, true, false, true]
      (-1090862899414) (-1090862899413) 1000000000 2194
      1000000000 = true := by
    decide +kernel
  have h : TrialBounds 1024 (ringMPS tensor 1024)
      (((-1090862899414 : ℤ) : ℝ) / (1000000000 : ℤ))
      (((-1090862899413 : ℤ) : ℝ) / (1000000000 : ℤ)) (((2194 : ℤ) : ℝ) / (1000000000 : ℤ)) :=
    trialBounds_of_check tensorZ finProdFinEquiv 1020 _ (by decide +kernel) (by norm_num)
      (by norm_num) hc
  convert h using 1 <;> norm_num

/-- **1024 sites.** `-1090.862905011 ≤ E₀(1024) ≤ -1090.862899413`,
and the weight of the trial state outside the ground state is at most `0.00001428`. -/
theorem certified_1024 : Certified 1024 (ringMPS tensor 1024) (-1090.862905011)
    (-1090.862899413) 0.00001428 :=
  certified_of_bounds (p := 6) (t := 0.000000956) (by norm_num) (by norm_num) (by decide)
    (by norm_num) (by decide) spectrum6_ge trial_1024 (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-- **The ground state of the Ising ring of 1024 sites**, written out: the level `m₀` lies
more than `0.392` below every other level,
`-1090.862905011 ≤ E₀ ≤ -1090.862899413`,
and the matrix-product state `ψ = ringMPS tensor 1024` is nonzero with weight at most
`0.00001428 ‖ψ‖²` outside the ground state (`eigWeight … ψ m₀ = |⟨φ₀, ψ⟩|²` for the unit
eigenvector `φ₀` of the level `m₀`). -/
theorem ground_state_1024 :
    ∃ m₀ : Fin 1024 → Fin 2,
      (∀ m, m ≠ m₀ → (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 1024 m₀ + 0.392 <
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 1024 m) ∧
      (-1090.862905011) ≤
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 1024 m₀ ∧
      (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 1024 m₀ ≤
        (-1090.862899413) ∧
      nsq (ringMPS tensor 1024) -
          eigWeight ((IsingLongitudinal.model (1 / 4) (1 / 20)).hamiltonian_isHermitian 1024)
            (ringMPS tensor 1024) m₀ ≤
        0.00001428 * nsq (ringMPS tensor 1024) ∧
      0 < nsq (ringMPS tensor 1024) :=
  certified_1024

/-! ### 65536 sites -/

/-- Energy and variance of the trial state on 65536 sites, from the integer moments evaluated
by the kernel: `-69815.225562488 ≤ ⟨H⟩ ≤ -69815.225562487`,
`⟨H²⟩ - ⟨H⟩² ≤ 0.0001404`. -/
theorem trial_65536 : TrialBounds 65536 (ringMPS tensor 65536) (-69815.225562488) (-69815.225562487)
    0.0001404 := by
  have hc : trialCheck tensorZ finProdFinEquiv (65532 + 4)
      [true, true, true, true, true, true, true, true, true, true, true, true, true, false, true]
      (-69815225562488) (-69815225562487) 1000000000 1404
      10000000 = true := by
    decide +kernel
  have h : TrialBounds 65536 (ringMPS tensor 65536)
      (((-69815225562488 : ℤ) : ℝ) / (1000000000 : ℤ))
      (((-69815225562487 : ℤ) : ℝ) / (1000000000 : ℤ)) (((1404 : ℤ) : ℝ) / (10000000 : ℤ)) :=
    trialBounds_of_check tensorZ finProdFinEquiv 65532 _ (by decide +kernel) (by norm_num)
      (by norm_num) hc
  convert h using 1 <;> norm_num

/-- **65536 sites.** `-69815.225920708 ≤ E₀(65536) ≤ -69815.225562487`,
and the weight of the trial state outside the ground state is at most `0.0009139`. -/
theorem certified_65536 : Certified 65536 (ringMPS tensor 65536) (-69815.225920708)
    (-69815.225562487) 0.0009139 :=
  certified_of_bounds (p := 6) (t := 0.0000612) (by norm_num) (by norm_num) (by decide)
    (by norm_num) (by decide) spectrum6_ge trial_65536 (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-- **The ground state of the Ising ring of 65536 sites**, written out: the level `m₀` lies
more than `0.392` below every other level,
`-69815.225920708 ≤ E₀ ≤ -69815.225562487`,
and the matrix-product state `ψ = ringMPS tensor 65536` is nonzero with weight at most
`0.0009139 ‖ψ‖²` outside the ground state (`eigWeight … ψ m₀ = |⟨φ₀, ψ⟩|²` for the unit
eigenvector `φ₀` of the level `m₀`). -/
theorem ground_state_65536 :
    ∃ m₀ : Fin 65536 → Fin 2,
      (∀ m, m ≠ m₀ → (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 65536 m₀ + 0.392 <
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 65536 m) ∧
      (-69815.225920708) ≤
        (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 65536 m₀ ∧
      (IsingLongitudinal.model (1 / 4) (1 / 20)).spectrum 65536 m₀ ≤
        (-69815.225562487) ∧
      nsq (ringMPS tensor 65536) -
          eigWeight ((IsingLongitudinal.model (1 / 4) (1 / 20)).hamiltonian_isHermitian 65536)
            (ringMPS tensor 65536) m₀ ≤
        0.0009139 * nsq (ringMPS tensor 65536) ∧
      0 < nsq (ringMPS tensor 65536) :=
  certified_65536

end CertifiedGroundStates.Ising

#print axioms CertifiedGroundStates.Ising.ground_state_64
#print axioms CertifiedGroundStates.Ising.ground_state_1024
#print axioms CertifiedGroundStates.Ising.ground_state_65536
