/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.FractionalCappedMass
public import CertifiedGaps.ProjectedCriterion.Scales

/-! Adjacent-scale maximum principle. Rates are log traces divided by Nᵢ Nⱼ.
The larger of the two orientations is used at each edge, without assuming symmetry. -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedCriterion

open Real Filter

def target (j : ℕ) := log (U j) / N j ^ 2

def level (j : ℕ) (x : ℝ) := exp (x * N j ^ 2)

theorem atTarget (j : ℕ) : level j (target j) = U j :=
  (congrArg exp (div_mul_cancel₀ _ (pow_ne_zero 2 (nPos j).ne'))).trans (exp_log (uPos j))

theorem below {j : ℕ} {x : ℝ} (h : x ≤ target j) : level j x ≤ U j :=
  (exp_le_exp.mpr (mul_le_mul_of_nonneg_right h (sq_nonneg _))).trans_eq (atTarget j)

/-- Section VII's three moment relations at fixed index j+2. The weights include
the common shift μ. Partial sums allow countably many spatial eigenvalues. -/
def Moments (edge : ℕ → ℝ) : Prop :=
  ∀ (j : ℕ) (μ : ℝ), 0 < μ →
    ∃ z : ℕ → ℝ, (∀ i, 0 ≤ z i) ∧
      (∀ s : Finset ℕ, ∑ i ∈ s, z i ≤ level j (edge j - μ) ^ (ratio j * ratio (j + 1))) ∧
      (∀ i, z i ^ (ratio j * ratio (j + 1)) ≤ level (j + 2) (edge (j + 2) - μ)) ∧
      HasSum (fun i => z i ^ ratio j) (level (j + 1) (edge (j + 1) - μ) ^ ratio (j + 1))

theorem noPeak {edge : ℕ → ℝ} (mom : Moments edge) (j : ℕ) (μ : ℝ) (hμ : 0 < μ)
    (left : edge j - μ ≤ target j) (right : edge (j + 2) - μ ≤ target (j + 2))
    (peak : edge (j + 1) - μ = target (j + 1)) : False :=
  let ⟨c, d, hd, hdc, hc, hs, strict⟩ := crosses j
  let ⟨z, hz, mass, cap, total⟩ := mom j μ hμ
  have hp : 1 ≤ ratio j := le_trans (by norm_num) (ratioBounds j).1
  have hpr := mul_pos (ratioPos j) (ratioPos (j + 1))
  have hcap (i) : z i ≤ c :=
    (rpow_le_rpow_iff (hz i) (hd.trans hdc) hpr).mp ((cap i).trans ((below right).trans hc))
  have hmass (s) := (mass s).trans
    ((rpow_le_rpow (exp_pos _).le (below left) hpr.le).trans hs)
  have bound : level (j + 1) (edge (j + 1) - μ) ^ ratio (j + 1) ≤ c ^ ratio j + d ^ ratio j :=
    le_of_tendsto total (Eventually.of_forall fun s =>
      sum_rpow_le_pair s z (fun i _ ↦ hz i) (fun i _ ↦ hcap i) (hmass s) hd hdc hp)
  strict.not_ge (by simpa only [peak, atTarget] using bound)

/-- A positive excess over the proposed envelope must attain a maximum.
Only the upper half of the bulk limit is needed. -/
theorem maximumExcess {edge : ℕ → ℝ}
    (bulk : ∀ ε > (0 : ℝ), ∃ k, ∀ j ≥ k, edge j ≤ ε)
    (i : ℕ) (hi : target i < edge i) :
    ∃ k, 0 < edge k - target k ∧ ∀ j, edge j - target j ≤ edge k - target k :=
  let f := fun j => edge j - target j
  have pos : 0 < f i := sub_pos.mpr hi
  let ⟨n, hn⟩ := bulk (f i) pos
  let s := Finset.range (n + i + 1)
  have hi' : i ∈ s := Finset.mem_range.mpr (by omega)
  let ⟨k, _, hk⟩ := Finset.exists_max_image s f ⟨i, hi'⟩
  ⟨k, pos.trans_le (hk i hi'), fun j =>
    if h : j < n + i + 1 then hk j (Finset.mem_range.mpr h)
    else
      have ht : 0 ≤ target j := div_nonneg (log_nonneg (uLower j)) (sq_nonneg _)
      (sub_le_self _ ht).trans ((hn j (by omega)).trans (hk i hi'))⟩

/-- Lemma 3 for the refined scales. -/
theorem comparison {edge : ℕ → ℝ} (mom : Moments edge)
    (bulk : ∀ ε > (0 : ℝ), ∃ k, ∀ j ≥ k, edge j ≤ ε)
    (seed : edge 0 ≤ target 0) (i : ℕ) : edge i ≤ target i :=
  le_of_not_gt fun h =>
    let ⟨k, hk, hmax⟩ := maximumExcess bulk i h
    match k with
    | 0 => (not_lt.mpr seed) (sub_pos.mp hk)
    | j + 1 => noPeak mom j _ hk (by linarith [hmax j]) (by linarith [hmax (j + 2)]) (by ring)

end CertifiedGaps.ProjectedCriterion
