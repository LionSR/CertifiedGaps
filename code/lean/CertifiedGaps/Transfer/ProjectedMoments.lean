/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.FractionalCappedMass
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Topology.Algebra.InfiniteSum.Order

/-!
# Spatial moments of a projected trace

A single spectrum at fixed temperature gives all positive even lengths. Its moments
control intermediate lengths as well as the columns of the comparison grid.
-/

@[expose] public section

namespace CertifiedGaps.ProjectedCriterion

open Real Filter

/-- Two moments of the same list. Zero padding accommodates finite spectra. -/
def Lift (x y p : ℝ) : Prop :=
  ∃ z : ℕ → ℝ, (∀ i, 0 ≤ z i) ∧ HasSum z x ∧ HasSum (fun i => z i ^ p) y

theorem Lift.bound {x y p : ℝ} (h : Lift x y p) (hp : 1 ≤ p) : y ≤ x ^ p :=
  let ⟨z,hz,hx,hy⟩ := h
  have mass (s) := (hx.summable.sum_le_tsum s (fun j _ => hz j)).trans_eq hx.tsum_eq
  le_of_tendsto hy (Eventually.of_forall fun s =>
    sum_rpow_le_of_sum_le s z (fun i _ ↦ hz i) (mass s) hp)

/-- The nonnegative weights may be absolute eigenvalues since all lengths are even. -/
def Spatial (F : ℕ → ℝ → ℝ) : Prop :=
  ∀ t : ℝ, 0 < t → ∃ w : ℕ → ℝ, (∀ k, 0 ≤ w k) ∧
    ∀ n : ℕ, Even n → 0 < n → HasSum (fun k => w k ^ (n : ℝ)) (F n t)

variable {F : ℕ → ℝ → ℝ} {n L : ℕ} {t : ℝ}

/-- Raising the weights at length n to the power L/n gives the trace at length L. -/
theorem Spatial.lift (h : Spatial F) (hn : Even n) (hl : Even L)
    (pn : 0 < n) (pl : 0 < L) (ht : 0 < t) : Lift (F n t) (F L t) ((L : ℝ) / n) := by
  obtain ⟨w, hw, hs⟩ := h t ht
  refine ⟨_, fun k => rpow_nonneg (hw k) _, hs n hn pn, ?_⟩
  have ne : (n : ℝ) ≠ 0 := by positivity
  simpa only [← rpow_mul (hw _), mul_div_cancel₀ _ ne] using hs L hl pl

/-- Positivity at one length rules out a zero spectrum. -/
theorem Spatial.pos (h : Spatial F) (hn : Even n) (hl : Even L)
    (pn : 0 < n) (pl : 0 < L) (ht : 0 < t) (pos : 0 < F L t) : 0 < F n t := by
  obtain ⟨w, hw, hs⟩ := h t ht
  have ex : ∃ k, 0 < w k := by
    by_contra! hzero
    have zero (k) : w k = 0 := le_antisymm (hzero k) (hw k)
    have ne : (L : ℝ) ≠ 0 := by positivity
    have hz : HasSum (fun _ : ℕ => (0 : ℝ)) (F L t) := by
      simpa only [zero, zero_rpow ne] using hs L hl pl
    exact pos.ne (hasSum_zero.unique hz)
  obtain ⟨k, hk⟩ := ex
  have sum := hs n hn pn
  exact (rpow_pos_of_pos hk _).trans_le ((sum.summable.le_tsum k
    (fun j _ => rpow_nonneg (hw j) _)).trans_eq sum.tsum_eq)

end CertifiedGaps.ProjectedCriterion
