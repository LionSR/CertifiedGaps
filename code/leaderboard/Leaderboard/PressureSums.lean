/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Mathlib.Analysis.MeanInequalitiesPow
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Topology.Algebra.InfiniteSum.Order
import Mathlib.Topology.Algebra.InfiniteSum.Real

/-!
# Capped power sums

The power-sum inequalities of `code/models/spin1_all_lengths/METHOD.md`, Section 3. A partition
function is a sum of weights `wᵢ ≥ 0`, and at `r` times the inverse temperature (or the length) it
is `∑ wᵢ ^ r`. If the sum is at most `S` and the largest weight is at most `C`, then

* `sum_rpow_le_capped`: `∑ wᵢ ^ r ≤ C ^ r + m ((S - C)₊ / m) ^ r` when the second largest weight
  occurs at least `m` times (`m u ≤` the sum of the weights other than the largest);
* `sum_rpow_le_cap` and `hasSum_rpow_le_cap`: the case `m = 1`, which needs only `wᵢ ≤ C`;
* `sum_rpow_le_trials`: with `m = 3` and lower bounds `δ bᵢ` on other weights,
  `∑ wᵢ ^ r ≤ C ^ r + 3 ((δ (S - B) - C)₊ / 3) ^ r + δ ^ r ∑ bᵢ ^ r`, where `B = ∑ bᵢ` and the sum
  is at most `δ S` with `S ≤ 4` and `δ ≤` the largest weight.
-/

namespace Leaderboard.Pressure

open Finset

/-- `w ^ r = w * w ^ (r - 1)` for `w ≥ 0` and `r ≥ 1`. -/
theorem rpow_eq_mul_rpow_sub_one {w r : ℝ} (hw : 0 ≤ w) (hr : 1 ≤ r) :
    w ^ r = w * w ^ (r - 1) := by
  rcases hw.eq_or_lt with rfl | hw
  · rw [Real.zero_rpow (by linarith), zero_mul]
  · rw [Real.rpow_sub_one hw.ne', mul_div_cancel₀ _ hw.ne']

/-- The tangent line of `x ↦ x ^ r` at `y` lies below the graph. -/
theorem rpow_tangent {x y r : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hr : 1 ≤ r) :
    y ^ r + r * y ^ (r - 1) * (x - y) ≤ x ^ r := by
  rcases hy.eq_or_lt with rfl | hy
  · rcases hr.eq_or_lt with rfl | hr1
    · simp
    · rw [Real.zero_rpow (by linarith), Real.zero_rpow (by linarith)]
      simpa using Real.rpow_nonneg hx r
  · have hs : -1 ≤ x / y - 1 := by
      have := div_nonneg hx hy.le
      linarith
    have hB := one_add_mul_self_le_rpow_one_add hs hr
    have e1 : 1 + (x / y - 1) = x / y := by ring
    rw [e1, Real.div_rpow hx hy.le] at hB
    have hyr : 0 < y ^ r := Real.rpow_pos_of_pos hy r
    have h2 := mul_le_mul_of_nonneg_right hB hyr.le
    rw [div_mul_cancel₀ _ hyr.ne'] at h2
    rw [Real.rpow_sub_one hy.ne']
    calc y ^ r + r * (y ^ r / y) * (x - y) = (1 + r * (x / y - 1)) * y ^ r := by
          field_simp
      _ ≤ x ^ r := h2

/-- `g ↦ g ^ r + m ((R - g) / m) ^ r` grows above `R / (m + 1)`. -/
theorem phi_le {m r R g C : ℝ} (hm : 0 < m) (hr : 1 ≤ r) (hg0 : 0 ≤ g) (hg : R ≤ (m + 1) * g)
    (hgR : g ≤ R) (hgC : g ≤ C) :
    g ^ r + m * ((R - g) / m) ^ r ≤ C ^ r + m * (max (R - C) 0 / m) ^ r := by
  set a := (R - g) / m with ha
  set b := max (R - C) 0 / m with hb
  have ha0 : 0 ≤ a := div_nonneg (by linarith) hm.le
  have hb0 : 0 ≤ b := div_nonneg (le_max_right _ _) hm.le
  have hag : a ≤ g := by
    rw [ha, div_le_iff₀ hm]
    nlinarith
  have hmab : m * (a - b) ≤ C - g := by
    have h1 : m * a = R - g := by rw [ha]; field_simp
    have h2 : m * b = max (R - C) 0 := by rw [hb]; field_simp
    rw [mul_sub, h1, h2]
    have := le_max_left (R - C) 0
    linarith
  have hba : b ≤ a := by
    rw [hb, ha]
    exact div_le_div_of_nonneg_right (max_le (by linarith) (by linarith)) hm.le
  have t1 := rpow_tangent (r := r) (le_trans hg0 hgC) hg0 hr
  have t2 := rpow_tangent (r := r) hb0 ha0 hr
  have hr1 : 0 ≤ r - 1 := by linarith
  have hmono : a ^ (r - 1) ≤ g ^ (r - 1) := Real.rpow_le_rpow ha0 hag hr1
  have hga : 0 ≤ g ^ (r - 1) := Real.rpow_nonneg hg0 _
  have haa : 0 ≤ a ^ (r - 1) := Real.rpow_nonneg ha0 _
  have hr0 : 0 ≤ r := by linarith
  -- m a^r - m b^r ≤ r a^(r-1) m (a - b) ≤ r g^(r-1) (C - g) ≤ C^r - g^r
  have h3 : m * a ^ r - m * b ^ r ≤ r * a ^ (r - 1) * (m * (a - b)) := by
    have : a ^ r - b ^ r ≤ r * a ^ (r - 1) * (a - b) := by linarith
    nlinarith
  have h4 : r * a ^ (r - 1) * (m * (a - b)) ≤ r * g ^ (r - 1) * (C - g) := by
    have hab : 0 ≤ m * (a - b) := mul_nonneg hm.le (by linarith)
    calc r * a ^ (r - 1) * (m * (a - b)) ≤ r * g ^ (r - 1) * (m * (a - b)) := by
          apply mul_le_mul_of_nonneg_right _ hab
          exact mul_le_mul_of_nonneg_left hmono hr0
      _ ≤ r * g ^ (r - 1) * (C - g) :=
          mul_le_mul_of_nonneg_left hmab (mul_nonneg hr0 hga)
  linarith

/-- `S ↦ m ((S - C)₊ / m) ^ r` is nondecreasing. -/
theorem tail_mono {m r S S' C : ℝ} (hm : 0 < m) (hr : 1 ≤ r) (hS : S' ≤ S) :
    m * (max (S' - C) 0 / m) ^ r ≤ m * (max (S - C) 0 / m) ^ r := by
  apply mul_le_mul_of_nonneg_left _ hm.le
  apply Real.rpow_le_rpow (div_nonneg (le_max_right _ _) hm.le) _ (by linarith)
  exact div_le_div_of_nonneg_right (max_le_max (by linarith) le_rfl) hm.le

variable {ι : Type*}

/-- **Capped power sums with multiplicity.** The weights `wᵢ ≥ 0` have sum at most `S`, the
largest one `w i₀` is at most `C`, the others are at most `u`, and `m u` is at most their sum
(the second largest weight occurs at least `m` times). Then
`∑ wᵢ ^ r ≤ C ^ r + m ((S - C)₊ / m) ^ r` for `r ≥ 1`. -/
theorem sum_rpow_le_capped [DecidableEq ι] (s : Finset ι) (w : ι → ℝ) {m r S C u : ℝ}
    (hm : 0 < m) (hr : 1 ≤ r) (hw : ∀ i ∈ s, 0 ≤ w i) {i₀ : ι} (hi₀ : i₀ ∈ s)
    (hmax : ∀ i ∈ s, w i ≤ w i₀) (hC : w i₀ ≤ C) (hu0 : 0 ≤ u)
    (hu : ∀ i ∈ s.erase i₀, w i ≤ u) (hmu : m * u ≤ ∑ i ∈ s.erase i₀, w i)
    (hS : ∑ i ∈ s, w i ≤ S) :
    ∑ i ∈ s, w i ^ r ≤ C ^ r + m * (max (S - C) 0 / m) ^ r := by
  set g := w i₀ with hg
  set rest := ∑ i ∈ s.erase i₀, w i with hrest
  set S' := ∑ i ∈ s, w i with hS'
  have hg0 : 0 ≤ g := hw i₀ hi₀
  have hr1 : 0 ≤ r - 1 := by linarith
  have hsplit : S' = g + rest := by rw [hS', hrest, add_sum_erase s w hi₀]
  have hsplit' : ∑ i ∈ s, w i ^ r = g ^ r + ∑ i ∈ s.erase i₀, w i ^ r := by
    rw [add_sum_erase s (fun i ↦ w i ^ r) hi₀]
  have hrest0 : 0 ≤ rest := sum_nonneg fun i hi ↦ hw i (mem_of_mem_erase hi)
  have hC0 : 0 ≤ C := hg0.trans hC
  refine le_trans ?_ (add_le_add le_rfl (tail_mono hm hr hS))
  by_cases hcase : S' ≤ (m + 1) * g
  · -- the largest weight carries at least the fraction `1/(m+1)`
    have h1 : ∑ i ∈ s.erase i₀, w i ^ r ≤ u ^ (r - 1) * rest := by
      rw [hrest, mul_sum]
      refine sum_le_sum fun i hi ↦ ?_
      have hwi := hw i (mem_of_mem_erase hi)
      rw [rpow_eq_mul_rpow_sub_one hwi hr, mul_comm]
      exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hwi (hu i hi) hr1) hwi
    have hum : u ≤ rest / m := by rw [le_div_iff₀ hm]; linarith
    have h2 : u ^ (r - 1) * rest ≤ m * (rest / m) ^ r := by
      rw [rpow_eq_mul_rpow_sub_one (div_nonneg hrest0 hm.le) hr]
      have : m * (rest / m * (rest / m) ^ (r - 1)) = (rest / m) ^ (r - 1) * rest := by
        field_simp
      rw [this]
      exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hu0 hum hr1) hrest0
    have h3 := phi_le (m := m) (r := r) (R := S') (g := g) (C := C) hm hr hg0 hcase
      (by linarith) hC
    have h4 : rest = S' - g := by linarith
    rw [hsplit']
    rw [h4] at h1 h2
    linarith
  · -- every weight is small
    rw [not_le] at hcase
    have hm1 : 0 < m + 1 := by linarith
    have hS'0 : 0 ≤ S' := by linarith
    have h1 : ∑ i ∈ s, w i ^ r ≤ g ^ (r - 1) * S' := by
      rw [hS', mul_sum]
      refine sum_le_sum fun i hi ↦ ?_
      have hwi := hw i hi
      rw [rpow_eq_mul_rpow_sub_one hwi hr, mul_comm]
      exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hwi (hmax i hi) hr1) hwi
    by_cases hC' : S' / (m + 1) ≤ C
    · set g' := S' / (m + 1) with hg'
      have hg'0 : 0 ≤ g' := div_nonneg hS'0 hm1.le
      have hgg' : g ≤ g' := by rw [hg', le_div_iff₀ hm1]; linarith
      have e1 : (m + 1) * g' = S' := by rw [hg']; field_simp
      have e2 : (S' - g') / m = g' := by
        rw [div_eq_iff hm.ne']
        linarith
      have h3 := phi_le (m := m) (r := r) (R := S') (g := g') (C := C) hm hr hg'0 e1.ge
        (by nlinarith) hC'
      rw [e2] at h3
      have h5 : g ^ (r - 1) * S' ≤ g' ^ (r - 1) * S' :=
        mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hg0 hgg' hr1) hS'0
      have h6 : g' ^ (r - 1) * S' = g' ^ r + m * g' ^ r := by
        rw [rpow_eq_mul_rpow_sub_one hg'0 hr, ← e1]
        ring
      linarith
    · rw [not_le] at hC'
      have hCS : (m + 1) * C < S' := by rwa [lt_div_iff₀ hm1, mul_comm] at hC'
      have hmaxe : max (S' - C) 0 = S' - C := max_eq_left (by nlinarith)
      rw [hmaxe]
      have hq0 : 0 ≤ (S' - C) / m := div_nonneg (by nlinarith) hm.le
      have hCq : C ≤ (S' - C) / m := by rw [le_div_iff₀ hm]; linarith
      have h5 : g ^ (r - 1) * S' ≤ C ^ (r - 1) * S' :=
        mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hg0 hC hr1) hS'0
      have h6 : C ^ (r - 1) * S' = C ^ r + C ^ (r - 1) * (S' - C) := by
        rw [rpow_eq_mul_rpow_sub_one hC0 hr]
        ring
      have h7 : C ^ (r - 1) * (S' - C) ≤ m * ((S' - C) / m) ^ r := by
        rw [rpow_eq_mul_rpow_sub_one hq0 hr]
        have : m * ((S' - C) / m * ((S' - C) / m) ^ (r - 1)) =
            ((S' - C) / m) ^ (r - 1) * (S' - C) := by
          field_simp
        rw [this]
        exact mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hC0 hCq hr1) (by nlinarith)
      linarith

/-- **Capped power sums.** If the weights `0 ≤ wᵢ ≤ C` have sum at most `S`, then
`∑ wᵢ ^ r ≤ C ^ r + (S - C)₊ ^ r` for `r ≥ 1`. -/
theorem sum_rpow_le_cap (s : Finset ι) (w : ι → ℝ) {r S C : ℝ} (hr : 1 ≤ r) (hC0 : 0 ≤ C)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hC : ∀ i ∈ s, w i ≤ C) (hS : ∑ i ∈ s, w i ≤ S) :
    ∑ i ∈ s, w i ^ r ≤ C ^ r + max (S - C) 0 ^ r := by
  classical
  have hnn : 0 ≤ C ^ r + max (S - C) 0 ^ r :=
    add_nonneg (Real.rpow_nonneg hC0 _) (Real.rpow_nonneg (le_max_right _ _) _)
  rcases s.eq_empty_or_nonempty with rfl | hne
  · simpa using hnn
  obtain ⟨i₀, hi₀, hmax⟩ := exists_max_image s w hne
  rcases (s.erase i₀).eq_empty_or_nonempty with he | hne'
  · rw [← add_sum_erase s (fun i ↦ w i ^ r) hi₀, he, sum_empty, add_zero]
    have := Real.rpow_le_rpow (hw i₀ hi₀) (hC i₀ hi₀) (by linarith : (0 : ℝ) ≤ r)
    have h2 := Real.rpow_nonneg (le_max_right (S - C) 0) r
    linarith
  obtain ⟨i₁, hi₁, hmax'⟩ := exists_max_image (s.erase i₀) w hne'
  have h := sum_rpow_le_capped s w (m := 1) (u := w i₁) one_pos hr hw hi₀ hmax (hC i₀ hi₀)
    (hw i₁ (mem_of_mem_erase hi₁)) hmax'
    (by
      rw [one_mul]
      exact single_le_sum (fun i hi ↦ hw i (mem_of_mem_erase hi)) hi₁) hS
  simpa using h

/-- `sum_rpow_le_cap` for summable families: if `0 ≤ wᵢ ≤ C` sum to at most `S`, then
`∑ wᵢ ^ r ≤ C ^ r + (S - C)₊ ^ r`. -/
theorem hasSum_rpow_le_cap {w : ι → ℝ} {r S Z Zr C : ℝ} (hr : 1 ≤ r) (hC0 : 0 ≤ C)
    (hw : ∀ i, 0 ≤ w i) (hC : ∀ i, w i ≤ C) (hZ : HasSum w Z) (hS : Z ≤ S)
    (hZr : HasSum (fun i ↦ w i ^ r) Zr) : Zr ≤ C ^ r + max (S - C) 0 ^ r :=
  hasSum_le_of_sum_le hZr fun s ↦ sum_rpow_le_cap s w hr hC0 (fun i _ ↦ hw i) (fun i _ ↦ hC i)
    ((sum_le_hasSum s (fun i _ ↦ hw i) hZ).trans hS)

/-- **Capped power sums with lower bounds on other weights.** The weights `wᵢ ≥ 0` have sum at
most `δ S` with `S ≤ 4`. The largest one `w i₀` lies in `[δ, C]`, three others (the set `T`) equal
`u`, and every remaining weight is at most `u` and at least `δ bᵢ`. With `B = ∑ bᵢ`,
`∑ wᵢ ^ r ≤ C ^ r + 3 ((δ (S - B) - C)₊ / 3) ^ r + δ ^ r ∑ bᵢ ^ r` for `r ≥ 1`. -/
theorem sum_rpow_le_trials [DecidableEq ι] (s : Finset ι) (w b : ι → ℝ) {r S C δ u : ℝ}
    (hr : 1 ≤ r) (hw : ∀ i ∈ s, 0 ≤ w i) {i₀ : ι} (hi₀ : i₀ ∈ s) {T : Finset ι}
    (hT : T ⊆ s.erase i₀) (hTc : T.card = 3) (hTu : ∀ i ∈ T, w i = u)
    (hu : ∀ i ∈ s.erase i₀, w i ≤ u) (hδ : 0 < δ) (hδg : δ ≤ w i₀) (hC : w i₀ ≤ C)
    (hb : ∀ i ∈ s.erase i₀ \ T, 0 ≤ b i ∧ δ * b i ≤ w i) (hS4 : S ≤ 4)
    (hS : ∑ i ∈ s, w i ≤ δ * S) :
    ∑ i ∈ s, w i ^ r ≤ C ^ r +
      3 * (max (δ * (S - ∑ i ∈ s.erase i₀ \ T, b i) - C) 0 / 3) ^ r +
      δ ^ r * ∑ i ∈ s.erase i₀ \ T, b i ^ r := by
  set g := w i₀ with hg
  set Q := s.erase i₀ \ T with hQ
  set B := ∑ i ∈ Q, b i with hB
  set R := δ * (S - B) with hR
  have hr0 : 0 ≤ r := by linarith
  have hr1 : 0 ≤ r - 1 := by linarith
  have hg0 : 0 ≤ g := hw i₀ hi₀
  have hu0 : 0 ≤ u := by
    obtain ⟨i, hi⟩ := card_pos.mp (by rw [hTc]; norm_num : 0 < T.card)
    rw [← hTu i hi]
    exact hw i (mem_of_mem_erase (hT hi))
  have hur : 0 ≤ u ^ (r - 1) := Real.rpow_nonneg hu0 _
  -- the three parts of the sum
  have hsplit : ∀ f : ι → ℝ, ∑ i ∈ s, f i = f i₀ + (∑ i ∈ T, f i + ∑ i ∈ Q, f i) := fun f ↦ by
    rw [← add_sum_erase s f hi₀, hQ, ← sum_sdiff hT, add_comm (∑ i ∈ s.erase i₀ \ T, f i)]
  have hT3 : ∀ f : ι → ℝ, (∀ i ∈ T, f i = f i₀ - f i₀ + (f i)) := fun f i _ ↦ by ring
  have hTw : ∑ i ∈ T, w i = 3 * u := by
    rw [sum_congr rfl hTu, sum_const, hTc]
    simp
  have hTr : ∑ i ∈ T, w i ^ r = 3 * u ^ r := by
    rw [sum_congr rfl fun i hi ↦ by rw [hTu i hi], sum_const, hTc]
    simp
  have hQmem : ∀ i ∈ Q, i ∈ s.erase i₀ := fun i hi ↦ (mem_sdiff.mp hi).1
  -- each remaining weight, by the tangent at `w i`
  have hQr : ∑ i ∈ Q, w i ^ r ≤
      δ ^ r * ∑ i ∈ Q, b i ^ r + r * u ^ (r - 1) * (∑ i ∈ Q, w i - δ * B) := by
    have : δ ^ r * ∑ i ∈ Q, b i ^ r + r * u ^ (r - 1) * (∑ i ∈ Q, w i - δ * B) =
        ∑ i ∈ Q, ((δ * b i) ^ r + r * u ^ (r - 1) * (w i - δ * b i)) := by
      rw [sum_add_distrib, ← mul_sum, sum_sub_distrib, ← mul_sum, mul_sum (a := δ ^ r)]
      congr 1
      exact sum_congr rfl fun i hi ↦ by rw [Real.mul_rpow hδ.le (hb i hi).1]
    rw [this]
    refine sum_le_sum fun i hi ↦ ?_
    obtain ⟨hbi, hbw⟩ := hb i hi
    have hwi := hw i (mem_of_mem_erase (hQmem i hi))
    have t := rpow_tangent (r := r) (mul_nonneg hδ.le hbi) hwi hr
    have hmono : w i ^ (r - 1) ≤ u ^ (r - 1) :=
      Real.rpow_le_rpow hwi (hu i (hQmem i hi)) hr1
    have : r * w i ^ (r - 1) * (w i - δ * b i) ≤ r * u ^ (r - 1) * (w i - δ * b i) :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hmono hr0) (by linarith)
    linarith
  have hB0 : 0 ≤ B := sum_nonneg fun i hi ↦ (hb i hi).1
  have hQB : δ * B ≤ ∑ i ∈ Q, w i := by
    rw [hB, mul_sum]
    exact sum_le_sum fun i hi ↦ (hb i hi).2
  have hmass : g + (3 * u + ∑ i ∈ Q, w i) ≤ δ * S := by
    have := hsplit w
    rw [hTw] at this
    linarith
  -- the tangent at `u`, evaluated at `(R - g) / 3`
  have hx0 : u ≤ (R - g) / 3 := by
    rw [le_div_iff₀ (by norm_num : (0 : ℝ) < 3), hR]
    nlinarith
  have t2 := rpow_tangent (r := r) (hu0.trans hx0) hu0 hr
  have hgR : g ≤ R := by
    have : 0 ≤ (R - g) / 3 := hu0.trans hx0
    linarith
  have hR4 : R ≤ (3 + 1) * g := by
    have : R ≤ δ * S := by rw [hR]; nlinarith
    nlinarith
  have h3 := phi_le (m := 3) (r := r) (R := R) (g := g) (C := C) (by norm_num) hr hg0 hR4 hgR hC
  have hfin : ∑ i ∈ s, w i ^ r ≤
      g ^ r + 3 * ((R - g) / 3) ^ r + δ ^ r * ∑ i ∈ Q, b i ^ r := by
    rw [hsplit fun i ↦ w i ^ r, hTr]
    have h5 : r * u ^ (r - 1) * (∑ i ∈ Q, w i - δ * B) ≤ r * u ^ (r - 1) * (R - g - 3 * u) := by
      apply mul_le_mul_of_nonneg_left _ (mul_nonneg hr0 hur)
      rw [hR]
      linarith
    have h6 : 3 * u ^ r + r * u ^ (r - 1) * (R - g - 3 * u) ≤ 3 * ((R - g) / 3) ^ r := by
      have : r * u ^ (r - 1) * (R - g - 3 * u) = 3 * (r * u ^ (r - 1) * ((R - g) / 3 - u)) := by
        ring
      linarith
    linarith
  linarith

end Leaderboard.Pressure
