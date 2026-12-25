/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.Comparison
public import CertifiedGaps.ProjectedCriterion.Window

/-! Conditional gap criterion for the projected and twisted trace of Paper V.
The identification of the trace and the physical excitation bounds are hypotheses. -/

@[expose] public section

namespace CertifiedGaps.ProjectedCriterion

open Real

/-- Inputs from the two power-sum representations and the bulk limit.
F is evaluated at a length in sites and an inverse temperature. -/
structure TraceLaws (F : ℕ → ℝ → ℝ) (edge : ℕ → ℝ) : Prop where
  moments : Moments edge
  bulk : ∀ ε > (0 : ℝ), ∃ k, ∀ j ≥ k, edge j ≤ ε
  start : level 0 (edge 0) ≤ F 256 72
  extend : ∀ L : ℕ, Even L → ∀ j, ratio j ≤ L / N j →
    F L (beta (N j)) ≤ level j (edge j) ^ ((L : ℝ) / N j)
  short : ∀ L : ℕ, Even L → 512 ≤ L → F L 32 ≤ F 256 32 ^ ((L : ℝ) / 256)
  positive : 0 ≤ F 256 32

/-- A singlet contributes directly. For nonzero spin we need six twisted weights
and the distributed twist cost 24/L. Here g is measured from the ground energy. -/
def Detected (F : ℕ → ℝ → ℝ) (L : ℕ) (g : ℝ) : Prop :=
  (∀ t : ℝ, 0 < t → exp (-t * g) ≤ F L t - 1) ∨
  (∀ t : ℝ, 0 < t → 6 * exp (-t * (g + 24 / L)) ≤ F L t - 1)

variable {F : ℕ → ℝ → ℝ} {edge : ℕ → ℝ} {L : ℕ} {g : ℝ}

theorem profile (laws : TraceLaws F edge) (seed : F 256 72 ≤ 1.068)
    (even : Even L) (j : ℕ) (h : 2 ≤ L / N j) :
    F L (beta (N j)) ≤ U j ^ ((L : ℝ) / N j) :=
  have start : edge 0 ≤ target 0 :=
    le_of_mul_le_mul_right (exp_le_exp.mp
      ((laws.start.trans seed).trans_eq (atTarget 0).symm)) (pow_pos (nPos 0) 2)
  (laws.extend L even j ((ratioBounds j).2.trans h)).trans
    (rpow_le_rpow (exp_pos _).le (below (comparison laws.moments laws.bulk start j))
      (by linarith))

theorem chargedTest {t : ℝ} (ht : 0 < t)
    (lower : 6 * exp (-t * (g + 24 / L)) ≤ F L t - 1)
    (upper : (F L t - 1) * exp (24 * t / L) < 6 * exp (-(t / 100))) :
    1 / 100 < g :=
  have h : 6 * exp (-t * g) < 6 * exp (-(t / 100)) := calc
    _ = 6 * exp (-t * (g + 24 / L)) * exp (24 * t / L) := by
      rw [mul_assoc, ← exp_add, show -t * (g + 24 / L) + 24 * t / L = -t * g by ring]
    _ < _ := (mul_le_mul_of_nonneg_right lower (exp_pos _).le).trans_lt upper
  have he := exp_lt_exp.mp (lt_of_mul_lt_mul_left h (by norm_num))
  lt_of_mul_lt_mul_left (by linarith : t * (1 / 100) < t * g) ht.le

theorem singletGap (laws : TraceLaws F edge) (seed : F 256 72 ≤ 1.068)
    (even : Even L) (size : 512 ≤ (L : ℝ))
    (seen : ∀ t : ℝ, 0 < t → exp (-t * g) ≤ F L t - 1) : 1 / 100 < g :=
  let ⟨j, hl, hu⟩ := cover (a := 2) (by norm_num) (by linarith : 2 * 256 ≤ (L : ℝ))
  have ht : 0 < beta (N j) := div_pos (mul_pos (by norm_num) (nPos j)) (by norm_num)
  have he : exp (-beta (N j) * g) < exp (-(beta (N j) / 100)) := calc
    _ ≤ _ := seen _ ht
    _ ≤ _ := sub_le_sub (profile laws seed even j hl) le_rfl
    _ ≤ U j ^ (5.5 : ℝ) - 1 :=
      sub_le_sub (rpow_le_rpow_of_exponent_le (uLower j) (by linarith)) le_rfl
    _ < _ := entries j
  lt_of_mul_lt_mul_left (by linarith [exp_lt_exp.mp he] :
    beta (N j) * (1 / 100) < beta (N j) * g) ht.le

theorem chargedGap (laws : TraceLaws F edge) (s72 : F 256 72 ≤ 1.068)
    (s32 : F 256 32 ≤ 1.36) (even : Even L) (size : 512 ≤ L)
    (seen : ∀ t : ℝ, 0 < t → 6 * exp (-t * (g + 24 / L)) ≤ F L t - 1) : 1 / 100 < g :=
  have hL : 512 ≤ (L : ℝ) := by exact_mod_cast size
  have pos : 0 < (L : ℝ) := by linarith
  if h : (L : ℝ) ≤ 704 then
    have hu := (laws.short L even size).trans
      (rpow_le_rpow laws.positive s32 (by positivity))
    have hw := shortWindow (d := (L : ℝ) / 256) (by linarith) (by linarith)
    have eq : (24 : ℝ) * 32 / L = 3 / (L / 256) := by field_simp; ring
    chargedTest (t := 32) (by norm_num) (seen _ (by norm_num))
      ((mul_le_mul_of_nonneg_right (sub_le_sub hu le_rfl) (exp_pos _).le).trans_lt
        (by rw [eq]; exact hw))
  else
    let ⟨j, hl, hu⟩ := cover (a := 2.75) (by norm_num) (by linarith : 2.75 * 256 ≤ (L : ℝ))
    have hn := nPos j
    have ht : 0 < beta (N j) := div_pos (mul_pos (by norm_num) hn) (by norm_num)
    have hw := longWindow j hl (by linarith)
    have eq : 24 * beta (N j) / L = 6.75 / (L / N j) := by unfold beta; field_simp; ring
    have hF := profile laws s72 even j (by linarith)
    chargedTest ht (seen _ ht)
      ((mul_le_mul_of_nonneg_right (sub_le_sub hF le_rfl) (exp_pos _).le).trans_lt
        (by rw [eq]; exact hw))

/-- Paper V, conditional on the trace laws, two finite enclosures and detection
of the first excitation, with energies ordered with multiplicity. -/
theorem gap (laws : TraceLaws F edge) (s72 : F 256 72 ≤ 1.068) (s32 : F 256 32 ≤ 1.36)
    (E₀ E₁ : ℕ → ℝ)
    (physical : ∀ L, Even L → 512 ≤ L → Detected F L (E₁ L - E₀ L))
    (L : ℕ) (even : Even L) (size : 512 ≤ L) : 1 / 100 < E₁ L - E₀ L :=
  (physical L even size).elim
    (singletGap laws s72 even (by exact_mod_cast size))
    (chargedGap laws s72 s32 even size)

end CertifiedGaps.ProjectedCriterion
