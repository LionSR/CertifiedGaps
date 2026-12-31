/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureSums
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# The finite pressure comparison

The maximum argument of `code/models/spin1_all_lengths/METHOD.md`, Section 4, for abstract data.

Shifted traces `F i j` live on a grid of lengths `ν i` and inverse temperatures `τ j`. `Sums`
states their power-sum structure in both directions: a largest thermal weight `g i ^ τ j`, a
largest spatial weight bounded by `F last j ^ (ν i / ν last)`, and the capped power-sum
inequalities for a move in time or in space, with multiplicities `mt` and `ms` of the second
weight. These statements are homogeneous, so they survive the shift `F i j ↦ e^{-μ ν i τ j} F i j`
(`Sums.shift`).

`Cert` is a finite certificate: rates `x i` and `y j`, upper bounds `1 + A i j`, a move for each
grid point, and one strict comparison per length and per inverse temperature. `le_of_cert` proves
`F i j ≤ 1 + A i j` from it. The proof shifts by the largest violation `μ` of the proposed rates,
propagates the bounds along the moves, and gets a contradiction with a strict comparison unless
`μ = 0`. Nothing is assumed about the rates beyond the certificate.
-/

namespace Leaderboard.Pressure

open Real

variable {M K : ℕ}

theorem exp_neg_rpow (a r : ℝ) : exp (-a) ^ r = exp (-(a * r)) := by
  rw [← Real.exp_mul]
  ring_nf

/-- A capped move scales with the weights. -/
theorem scale_move {σ F' Fk C₀ r m : ℝ} (hσ : 0 < σ) (hC₀ : 0 ≤ C₀) (hm : 0 < m)
    (h : F' ≤ C₀ ^ r + m * (max (Fk - C₀) 0 / m) ^ r) :
    σ ^ r * F' ≤ (σ * C₀) ^ r + m * (max (σ * Fk - σ * C₀) 0 / m) ^ r := by
  have hσr : 0 < σ ^ r := Real.rpow_pos_of_pos hσ r
  have e2 : max (σ * Fk - σ * C₀) 0 / m = σ * (max (Fk - C₀) 0 / m) := by
    rw [← mul_sub, ← mul_div_assoc, mul_max_of_nonneg _ _ hσ.le, mul_zero]
  rw [Real.mul_rpow hσ.le hC₀, e2, Real.mul_rpow hσ.le (div_nonneg (le_max_right _ _) hm.le)]
  calc σ ^ r * F' ≤ σ ^ r * (C₀ ^ r + m * (max (Fk - C₀) 0 / m) ^ r) :=
        mul_le_mul_of_nonneg_left h hσr.le
    _ = _ := by ring

/-- The power-sum structure of the shifted traces `F i j` at lengths `ν i` and inverse
temperatures `τ j`. `g i` is the largest thermal weight of length `i` per unit time, `last` is the
longest ring and `j₀` the first inverse temperature. At the lengths with `tr i`, lower bounds on
other weights are known at `τ j₀`: `Bb i` is their sum there, `Bd i j` the sum of their powers at
`τ j`, and `1 + Sb i` bounds the trace at `τ j₀`. -/
structure Sums (ν : Fin M → ℝ) (τ : Fin K → ℝ) (last : Fin M) (j₀ : Fin K) (mt ms : ℝ)
    (tr : Fin M → Prop) (Sb Bb : Fin M → ℝ) (Bd : Fin M → Fin K → ℝ)
    (F : Fin M → Fin K → ℝ) (g : Fin M → ℝ) : Prop where
  g_pos : ∀ i, 0 < g i
  /-- The largest thermal weight is a term of the trace. -/
  ground_le : ∀ i j, g i ^ τ j ≤ F i j
  /-- Monotonicity of power sums in the length. -/
  press_le : ∀ i j, F last j ^ (ν i / ν last) ≤ F i j
  /-- The input bounds at the first inverse temperature. -/
  base_le : ∀ i, F i j₀ ≤ 1 + Sb i
  /-- A move in time: the second thermal weight occurs `mt` times. -/
  time : ∀ i k j, k < j → ∀ C, g i ^ τ k ≤ C →
    F i j ≤ C ^ (τ j / τ k) + mt * (max (F i k - C) 0 / mt) ^ (τ j / τ k)
  /-- A move in space: the second spatial weight occurs `ms` times. -/
  space : ∀ j h i, h < i → ∀ C, F last j ^ (ν h / ν last) ≤ C →
    F i j ≤ C ^ (ν i / ν h) + ms * (max (F h j - C) 0 / ms) ^ (ν i / ν h)
  /-- A move in time from `τ j₀` with lower bounds on other weights. -/
  trial : ∀ i, tr i → ∃ δ, 0 < δ ∧ δ ≤ 1 ∧ ∀ j, j₀ < j → ∀ C, g i ^ τ j₀ ≤ C →
    F i j ≤ C ^ (τ j / τ j₀) +
      3 * (max (δ * (1 + Sb i - Bb i) - C) 0 / 3) ^ (τ j / τ j₀) + δ ^ (τ j / τ j₀) * Bd i j

variable {ν : Fin M → ℝ} {τ : Fin K → ℝ} {last : Fin M} {j₀ : Fin K} {mt ms : ℝ}
  {tr : Fin M → Prop} {Sb Bb : Fin M → ℝ} {Bd : Fin M → Fin K → ℝ}
  {F : Fin M → Fin K → ℝ} {g : Fin M → ℝ}

theorem Sums.F_pos (hS : Sums ν τ last j₀ mt ms tr Sb Bb Bd F g) (i : Fin M) (j : Fin K) :
    0 < F i j :=
  (Real.rpow_pos_of_pos (hS.g_pos i) _).trans_le (hS.ground_le i j)

/-- The structure survives the shift by `μ ≥ 0` per unit length and time. -/
theorem Sums.shift (hν : ∀ i, 0 < ν i) (hτ : ∀ j, 0 < τ j) (hmt : 0 < mt) (hms : 0 < ms)
    {μ : ℝ} (hμ : 0 ≤ μ) (hS : Sums ν τ last j₀ mt ms tr Sb Bb Bd F g) :
    Sums ν τ last j₀ mt ms tr Sb Bb Bd (fun i j ↦ exp (-(μ * ν i * τ j)) * F i j)
      (fun i ↦ exp (-(μ * ν i)) * g i) where
  g_pos i := mul_pos (exp_pos _) (hS.g_pos i)
  ground_le i j := by
    rw [Real.mul_rpow (exp_pos _).le (hS.g_pos i).le, exp_neg_rpow]
    exact mul_le_mul_of_nonneg_left (hS.ground_le i j) (exp_pos _).le
  press_le i j := by
    have hL := hν last
    rw [Real.mul_rpow (exp_pos _).le (hS.F_pos last j).le, exp_neg_rpow]
    have e : μ * ν last * τ j * (ν i / ν last) = μ * ν i * τ j := by field_simp
    rw [e]
    exact mul_le_mul_of_nonneg_left (hS.press_le i j) (exp_pos _).le
  base_le i := by
    have h1 : exp (-(μ * ν i * τ j₀)) ≤ 1 := by
      rw [exp_le_one_iff, neg_nonpos]
      exact mul_nonneg (mul_nonneg hμ (hν i).le) (hτ j₀).le
    calc exp (-(μ * ν i * τ j₀)) * F i j₀ ≤ 1 * F i j₀ :=
          mul_le_mul_of_nonneg_right h1 (hS.F_pos i j₀).le
      _ ≤ 1 + Sb i := by rw [one_mul]; exact hS.base_le i
  time i k j hk C hC := by
    set σ := exp (-(μ * ν i * τ k)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have hg : g i ^ τ k ≤ C / σ := by
      rw [le_div_iff₀ hσ0, mul_comm]
      rwa [Real.mul_rpow (exp_pos _).le (hS.g_pos i).le, exp_neg_rpow] at hC
    have hC0 : 0 ≤ C / σ := (Real.rpow_nonneg (hS.g_pos i).le _).trans hg
    have h := scale_move (r := τ j / τ k) hσ0 hC0 hmt (hS.time i k j hk _ hg)
    have e1 : σ ^ (τ j / τ k) = exp (-(μ * ν i * τ j)) := by
      have hk0 := hτ k
      rw [hσ, exp_neg_rpow]
      congr 2
      field_simp
    rwa [e1, mul_div_cancel₀ _ hσ0.ne'] at h
  space j h i hh C hC := by
    set σ := exp (-(μ * ν h * τ j)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have hL := hν last
    have hg : F last j ^ (ν h / ν last) ≤ C / σ := by
      rw [le_div_iff₀ hσ0, mul_comm]
      rw [Real.mul_rpow (exp_pos _).le (hS.F_pos last j).le, exp_neg_rpow] at hC
      have e : μ * ν last * τ j * (ν h / ν last) = μ * ν h * τ j := by field_simp
      rwa [e] at hC
    have hC0 : 0 ≤ C / σ := (Real.rpow_nonneg (hS.F_pos last j).le _).trans hg
    have h' := scale_move (r := ν i / ν h) hσ0 hC0 hms (hS.space j h i hh _ hg)
    have e1 : σ ^ (ν i / ν h) = exp (-(μ * ν i * τ j)) := by
      have hh0 := hν h
      rw [hσ, exp_neg_rpow]
      congr 2
      field_simp
    rwa [e1, mul_div_cancel₀ _ hσ0.ne'] at h'
  trial i hi := by
    obtain ⟨δ, hδ0, hδ1, hδ⟩ := hS.trial i hi
    set σ := exp (-(μ * ν i * τ j₀)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have hσ1 : σ ≤ 1 := by
      rw [hσ, exp_le_one_iff, neg_nonpos]
      exact mul_nonneg (mul_nonneg hμ (hν i).le) (hτ j₀).le
    refine ⟨σ * δ, mul_pos hσ0 hδ0, by nlinarith, fun j hj C hC ↦ ?_⟩
    have hg : g i ^ τ j₀ ≤ C / σ := by
      rw [le_div_iff₀ hσ0, mul_comm]
      rwa [Real.mul_rpow (exp_pos _).le (hS.g_pos i).le, exp_neg_rpow] at hC
    have hC0 : 0 ≤ C / σ := (Real.rpow_nonneg (hS.g_pos i).le _).trans hg
    have h := hδ j hj _ hg
    set r := τ j / τ j₀ with hr
    have e1 : σ ^ r = exp (-(μ * ν i * τ j)) := by
      have hk0 := hτ j₀
      rw [hσ, hr, exp_neg_rpow]
      congr 2
      field_simp
    have hσr : 0 < σ ^ r := Real.rpow_pos_of_pos hσ0 r
    have e2 : max (σ * δ * (1 + Sb i - Bb i) - C) 0 / 3 =
        σ * (max (δ * (1 + Sb i - Bb i) - C / σ) 0 / 3) := by
      have e : σ * δ * (1 + Sb i - Bb i) - C = σ * (δ * (1 + Sb i - Bb i) - C / σ) := by
        field_simp
      rw [e, ← mul_div_assoc, mul_max_of_nonneg _ _ hσ0.le, mul_zero]
    rw [← e1, e2, Real.mul_rpow hσ0.le (div_nonneg (le_max_right _ _) (by norm_num)),
      Real.mul_rpow hσ0.le hδ0.le]
    have e3 : C ^ r = σ ^ r * (C / σ) ^ r := by
      rw [← Real.mul_rpow hσ0.le hC0, mul_div_cancel₀ _ hσ0.ne']
    rw [e3]
    calc σ ^ r * F i j ≤ σ ^ r * ((C / σ) ^ r +
          3 * (max (δ * (1 + Sb i - Bb i) - C / σ) 0 / 3) ^ r + δ ^ r * Bd i j) :=
          mul_le_mul_of_nonneg_left h hσr.le
      _ = _ := by ring

/-- A finite certificate for the bounds `F i j ≤ 1 + A i j`: rates `x i` for the largest thermal
weights and `y j` for the pressures, a move for each grid point after the first inverse
temperature, and a strict comparison for each length and each inverse temperature. -/
structure Cert (ν : Fin M → ℝ) (τ : Fin K → ℝ) (last : Fin M) (j₀ : Fin K) (mt ms : ℝ)
    (tr : Fin M → Prop) (Sb Bb : Fin M → ℝ) (Bd : Fin M → Fin K → ℝ)
    (x : Fin M → ℝ) (y : Fin K → ℝ) (A : Fin M → Fin K → ℝ) : Prop where
  x_last : x last = 0
  j₀_le : ∀ j, j₀ ≤ j
  Bd_nonneg : ∀ i j, 0 ≤ Bd i j
  base : ∀ i, Sb i ≤ A i j₀
  step : ∀ i j, j₀ < j →
    (∃ k, k < j ∧ exp (x i * ν i * τ j) - 1 +
      mt * (max (A i k - (exp (x i * ν i * τ k) - 1)) 0 / mt) ^ (τ j / τ k) ≤ A i j) ∨
    (tr i ∧ exp (x i * ν i * τ j) - 1 +
      3 * (max (Sb i - Bb i - (exp (x i * ν i * τ j₀) - 1)) 0 / 3) ^ (τ j / τ j₀) +
      Bd i j ≤ A i j) ∨
    (∃ h, h < i ∧ exp (y j * ν i * τ j) - 1 +
      ms * (max (A h j - (exp (y j * ν h * τ j) - 1)) 0 / ms) ^ (ν i / ν h) ≤ A i j)
  thermal : ∀ i, i ≠ last → ∃ j, 1 + A i j < exp (x i * ν i * τ j)
  spatial : ∀ j, ∃ i, 1 + A i j < exp (y j * ν i * τ j)

/-- The candidates for the largest violation of the proposed rates. -/
noncomputable def violation (ν : Fin M → ℝ) (τ : Fin K → ℝ) (last : Fin M)
    (F : Fin M → Fin K → ℝ) (g : Fin M → ℝ) (x : Fin M → ℝ) (y : Fin K → ℝ) :
    Option (Fin M ⊕ Fin K) → ℝ
  | none => 0
  | some (Sum.inl i) => log (g i) / ν i - x i
  | some (Sum.inr j) => log (F last j) / (ν last * τ j) - y j

/-- **The finite pressure comparison.** A certificate bounds every shifted trace on the grid:
`F i j ≤ 1 + A i j`. -/
theorem le_of_cert {x : Fin M → ℝ} {y : Fin K → ℝ} {A : Fin M → Fin K → ℝ}
    (hν : ∀ i, 0 < ν i) (hτ : ∀ j, 0 < τ j) (hmt : 0 < mt) (hms : 0 < ms)
    (hS : Sums ν τ last j₀ mt ms tr Sb Bb Bd F g) (hg : g last = 1)
    (hc : Cert ν τ last j₀ mt ms tr Sb Bb Bd x y A) (i : Fin M) (j : Fin K) :
    F i j ≤ 1 + A i j := by
  obtain ⟨c, -, hmax⟩ := Finset.exists_max_image Finset.univ (violation ν τ last F g x y)
    ⟨none, Finset.mem_univ _⟩
  set μ := violation ν τ last F g x y c with hμdef
  have hμ0 : 0 ≤ μ := hmax none (Finset.mem_univ _)
  have hL := hν last
  set G : Fin M → Fin K → ℝ := fun i j ↦ exp (-(μ * ν i * τ j)) * F i j with hGdef
  have hG := hS.shift hν hτ hmt hms hμ0
  -- the proposed rates hold after the shift
  have capg : ∀ i, exp (-(μ * ν i)) * g i ≤ exp (x i * ν i) := fun i ↦ by
    have h1 : log (g i) / ν i - x i ≤ μ := hmax (some (Sum.inl i)) (Finset.mem_univ _)
    have h2 : log (g i) ≤ (x i + μ) * ν i := by
      rw [sub_le_iff_le_add, div_le_iff₀ (hν i)] at h1
      linarith
    have h3 : g i ≤ exp ((x i + μ) * ν i) := (Real.log_le_iff_le_exp (hS.g_pos i)).mp h2
    calc exp (-(μ * ν i)) * g i ≤ exp (-(μ * ν i)) * exp ((x i + μ) * ν i) :=
          mul_le_mul_of_nonneg_left h3 (exp_pos _).le
      _ = exp (x i * ν i) := by rw [← Real.exp_add]; ring_nf
  have capx : ∀ i k, (exp (-(μ * ν i)) * g i) ^ τ k ≤ exp (x i * ν i * τ k) := fun i k ↦ by
    rw [Real.exp_mul]
    exact Real.rpow_le_rpow (mul_pos (exp_pos _) (hS.g_pos i)).le (capg i) (hτ k).le
  have capL : ∀ j, G last j ≤ exp (y j * ν last * τ j) := fun j ↦ by
    have h1 : log (F last j) / (ν last * τ j) - y j ≤ μ :=
      hmax (some (Sum.inr j)) (Finset.mem_univ _)
    have h2 : log (F last j) ≤ (y j + μ) * (ν last * τ j) := by
      rw [sub_le_iff_le_add, div_le_iff₀ (mul_pos hL (hτ j))] at h1
      linarith
    have h3 : F last j ≤ exp ((y j + μ) * (ν last * τ j)) :=
      (Real.log_le_iff_le_exp (hS.F_pos last j)).mp h2
    calc G last j ≤ exp (-(μ * ν last * τ j)) * exp ((y j + μ) * (ν last * τ j)) :=
          mul_le_mul_of_nonneg_left h3 (exp_pos _).le
      _ = exp (y j * ν last * τ j) := by rw [← Real.exp_add]; ring_nf
  have capy : ∀ j h, G last j ^ (ν h / ν last) ≤ exp (y j * ν h * τ j) := fun j h ↦ by
    have e : y j * ν h * τ j = y j * ν last * τ j * (ν h / ν last) := by field_simp
    rw [e, Real.exp_mul]
    exact Real.rpow_le_rpow (hG.F_pos last j).le (capL j) (div_pos (hν h) hL).le
  -- propagate the bounds along the moves
  have key : ∀ j i, G i j ≤ 1 + A i j := by
    intro j
    induction j using WellFoundedLT.induction with
    | ind j ihj =>
      intro i
      induction i using WellFoundedLT.induction with
      | ind i ihi =>
        by_cases hj : j = j₀
        · rw [hj]
          have := hG.base_le i
          have := hc.base i
          linarith
        have hj' : j₀ < j := lt_of_le_of_ne (hc.j₀_le j) (Ne.symm hj)
        rcases hc.step i j hj' with ⟨k, hk, hk'⟩ | ⟨htr, hk'⟩ | ⟨h, hh, hh'⟩
        · have h1 := hG.time i k j hk _ (capx i k)
          have hk0 := hτ k
          have e : exp (x i * ν i * τ k) ^ (τ j / τ k) = exp (x i * ν i * τ j) := by
            rw [← Real.exp_mul]
            congr 1
            field_simp
          rw [e] at h1
          have h2 : max (G i k - exp (x i * ν i * τ k)) 0 / mt ≤
              max (A i k - (exp (x i * ν i * τ k) - 1)) 0 / mt := by
            apply div_le_div_of_nonneg_right _ hmt.le
            exact max_le_max (by linarith [ihj k hk i]) le_rfl
          have h3 := Real.rpow_le_rpow (div_nonneg (le_max_right _ _) hmt.le) h2
            (div_pos (hτ j) hk0).le
          have h4 := mul_le_mul_of_nonneg_left h3 hmt.le
          linarith
        · obtain ⟨δ, hδ0, hδ1, hδ⟩ := hG.trial i htr
          have h1 := hδ j hj' _ (capx i j₀)
          have hk0 := hτ j₀
          have hr0 : 0 ≤ τ j / τ j₀ := (div_pos (hτ j) hk0).le
          have e : exp (x i * ν i * τ j₀) ^ (τ j / τ j₀) = exp (x i * ν i * τ j) := by
            rw [← Real.exp_mul]
            congr 1
            field_simp
          rw [e] at h1
          have hC1 : 0 < exp (x i * ν i * τ j₀) := exp_pos _
          have h2 : max (δ * (1 + Sb i - Bb i) - exp (x i * ν i * τ j₀)) 0 / 3 ≤
              max (Sb i - Bb i - (exp (x i * ν i * τ j₀) - 1)) 0 / 3 := by
            apply div_le_div_of_nonneg_right _ (by norm_num)
            apply max_le _ (le_max_right _ _)
            by_cases hQ : 0 ≤ 1 + Sb i - Bb i
            · exact le_trans (by nlinarith) (le_max_left _ _)
            · exact le_trans (by nlinarith) (le_max_right _ _)
          have h3 := Real.rpow_le_rpow (div_nonneg (le_max_right _ _) (by norm_num)) h2 hr0
          have h4 : δ ^ (τ j / τ j₀) * Bd i j ≤ Bd i j := by
            have : δ ^ (τ j / τ j₀) ≤ 1 := Real.rpow_le_one hδ0.le hδ1 hr0
            have := mul_le_mul_of_nonneg_right this (hc.Bd_nonneg i j)
            linarith
          linarith
        · have h1 := hG.space j h i hh _ (capy j h)
          have hh0 := hν h
          have e : exp (y j * ν h * τ j) ^ (ν i / ν h) = exp (y j * ν i * τ j) := by
            rw [← Real.exp_mul]
            congr 1
            field_simp
          rw [e] at h1
          have h2 : max (G h j - exp (y j * ν h * τ j)) 0 / ms ≤
              max (A h j - (exp (y j * ν h * τ j) - 1)) 0 / ms := by
            apply div_le_div_of_nonneg_right _ hms.le
            exact max_le_max (by linarith [ihi h hh]) le_rfl
          have h3 := Real.rpow_le_rpow (div_nonneg (le_max_right _ _) hms.le) h2
            (div_pos (hν i) hh0).le
          have h4 := mul_le_mul_of_nonneg_left h3 hms.le
          linarith
  -- a positive violation contradicts a strict comparison
  have hμ : μ = 0 := by
    by_contra hne
    have hpos : 0 < μ := lt_of_le_of_ne hμ0 (Ne.symm hne)
    rcases c with _ | i | j
    · exact hne hμdef
    · by_cases hi : i = last
      · rw [hμdef, violation, hi, hg, hc.x_last] at hpos
        simp at hpos
      obtain ⟨j, hj⟩ := hc.thermal i hi
      have h1 : log (g i) = (x i + μ) * ν i := by
        have : μ = log (g i) / ν i - x i := hμdef
        have hi0 := hν i
        field_simp at this
        linarith
      have h2 : exp (-(μ * ν i)) * g i = exp (x i * ν i) := by
        rw [← Real.exp_log (hS.g_pos i), h1, ← Real.exp_add]
        ring_nf
      have h3 := hG.ground_le i j
      rw [h2, ← Real.exp_mul] at h3
      linarith [key j i]
    · obtain ⟨i, hi⟩ := hc.spatial j
      have h1 : log (F last j) = (y j + μ) * (ν last * τ j) := by
        have : μ = log (F last j) / (ν last * τ j) - y j := hμdef
        have hj0 := hτ j
        field_simp at this
        linarith
      have h2 : G last j = exp (y j * ν last * τ j) := by
        rw [hGdef]
        simp only
        rw [← Real.exp_log (hS.F_pos last j), h1, ← Real.exp_add]
        ring_nf
      have h3 : G last j ^ (ν i / ν last) ≤ G i j := hG.press_le i j
      rw [h2, ← Real.exp_mul] at h3
      have e : y j * ν last * τ j * (ν i / ν last) = y j * ν i * τ j := by field_simp
      rw [e] at h3
      linarith [key j i]
  have := key j i
  rw [hGdef] at this
  simp only [hμ, zero_mul, neg_zero, exp_zero, one_mul] at this
  exact this

end Leaderboard.Pressure
