/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureBridge
import Mathlib.Analysis.Convex.SpecificFunctions.Basic

/-!
# Between the lengths of the grid

For an even length `L` between adjacent grid lengths `l ≤ L ≤ h ≤ 2 l`, power-sum monotonicity
gives `e^{-a L t} Z_L(t) ≤ (1 + A(l, t))^{h/l} ≤ 1 + w`, `w = (h/l) A + (h/l - 1) A²`, and the
lowest level with three levels at the gap `Δ_L` gives `e^{-a L t} Z_L(t) ≥ 1 + 3 e^{-t Δ_L}`. A
grid time with `w < 3 e^{-c t}` (`interpOk`) proves `Δ_L > c` (`gap_between`, `gap_below`).

`TripletFirst e` states the hypothesis on the levels: a lowest level and three levels below
every other level.
-/

namespace Leaderboard.Pressure

open Real Finset CertifiedGaps

/-- `e^{-p/q} ≥ c / (wsc · 10 ^ k)` for the pair `(k, c) = eNegLo p q`. -/
theorem eNegLo_le_exp_neg (hc : constsOk = true) {p q : ℕ} (hq : 0 < q) :
    ((eNegLo p q).2 : ℝ) / ((wsc : ℝ) * 10 ^ (eNegLo p q).1) ≤ exp (-((p : ℝ) / q)) := by
  obtain ⟨h10, -, -⟩ := consts hc
  have hw := wsc_pos
  have hqR : (0 : ℝ) < q := by exact_mod_cast hq
  have hL : 0 < q * ln10Lo := Nat.mul_pos hq (by unfold ln10Lo; norm_num)
  set k := p * wsc / (q * ln10Lo) + 1 with hk
  have hkge : p * wsc ≤ k * (q * ln10Lo) := by
    have := Nat.lt_mul_div_succ (p * wsc) hL
    rw [Nat.mul_comm (q * ln10Lo)] at this
    exact this.le
  set c := eLo false (k * (q * ln10Lo) - p * wsc) (q * wsc) with hcdef
  have hpair : eNegLo p q = (k, c) := rfl
  rw [hpair]
  simp only
  have hf := eLo_pos_le (p := k * (q * ln10Lo) - p * wsc) (q := q * wsc)
    (Nat.mul_pos hq wsc_posN)
  rw [← hcdef] at hf
  have e : (((k * (q * ln10Lo) - p * wsc : ℕ) : ℝ)) / ((q * wsc : ℕ) : ℝ) =
      k * ((ln10Lo : ℝ) / wsc) - (p : ℝ) / q := by
    rw [Nat.cast_sub hkge]
    push_cast
    field_simp
  rw [e] at hf
  have h10k : (0 : ℝ) < 10 ^ k := by positivity
  have h1 : exp (k * ((ln10Lo : ℝ) / wsc) - (p : ℝ) / q) * ((10 : ℝ) ^ k)⁻¹ ≤
      exp (-((p : ℝ) / q)) := by
    have h4 : ((10 : ℝ) ^ k)⁻¹ = exp (-(k * log 10)) := by
      rw [Real.exp_neg, Real.exp_nat_mul, Real.exp_log (by norm_num)]
    rw [h4, ← Real.exp_add]
    apply Real.exp_le_exp.mpr
    have : (k : ℝ) * ((ln10Lo : ℝ) / wsc) ≤ k * log 10 :=
      mul_le_mul_of_nonneg_left h10 (by positivity)
    linarith
  refine le_trans ?_ h1
  rw [div_le_iff₀ (by positivity)]
  calc (c : ℝ) ≤ wsc * exp (k * ((ln10Lo : ℝ) / wsc) - (p : ℝ) / q) := hf
    _ = exp (k * ((ln10Lo : ℝ) / wsc) - (p : ℝ) / q) * ((10 : ℝ) ^ k)⁻¹ * (wsc * 10 ^ k) := by
        field_simp

/-- `e^{k p / q} ≤ N` from the check `rateOk`. -/
theorem exp_le_of_rateOk {p q k N : ℕ} (h : rateOk p q k N = true) :
    exp (k * ((p : ℝ) / q)) ≤ N := by
  simp only [rateOk, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨hq, hp⟩, hle⟩ := h
  have hw := wsc_pos
  have h1 := le_eHi_pos hq hp
  have h2 : exp ((p : ℝ) / q) ≤ (eHi false p q : ℝ) / wsc := by
    rw [le_div_iff₀ hw]
    linarith
  have h3 : ((eHi false p q : ℝ)) ^ k ≤ N * (wsc : ℝ) ^ k := by exact_mod_cast hle
  calc exp (k * ((p : ℝ) / q)) = exp ((p : ℝ) / q) ^ k := Real.exp_nat_mul _ _
    _ ≤ ((eHi false p q : ℝ) / wsc) ^ k := pow_le_pow_left₀ (exp_pos _).le h2 k
    _ = (eHi false p q : ℝ) ^ k / (wsc : ℝ) ^ k := div_pow _ _ _
    _ ≤ N := by
        rw [div_le_iff₀ (by positivity)]
        exact h3

/-- A lowest level `m₀` and three levels `T` below every other level. -/
def TripletFirst {κ : Type*} (e : κ → ℝ) : Prop :=
  ∃ (m₀ : κ) (T : Finset κ), (∀ m, e m₀ ≤ e m) ∧ m₀ ∉ T ∧ T.card = 3 ∧
    ∀ m ∈ T, ∀ m', m' ≠ m₀ → e m ≤ e m'

/-- The lowest level and three levels at `e₁` are terms of the trace. -/
theorem add_three_le_sum {κ : Type*} [Fintype κ] (e : κ → ℝ) {m₀ : κ} {T : Finset κ}
    (hT : m₀ ∉ T) (hc : T.card = 3) {e₁ : ℝ} (hTe : ∀ m ∈ T, e m = e₁) (t : ℝ) :
    exp (-(t * e m₀)) + 3 * exp (-(t * e₁)) ≤ ∑ m, exp (-(t * e m)) := by
  classical
  have h1 : ∑ m ∈ insert m₀ T, exp (-(t * e m)) = exp (-(t * e m₀)) + 3 * exp (-(t * e₁)) := by
    rw [Finset.sum_insert hT, Finset.sum_congr rfl fun m hm ↦ by rw [hTe m hm],
      Finset.sum_const, hc]
    simp
  rw [← h1]
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) fun _ _ _ ↦ (exp_pos _).le

/-- `(1 + A)^ρ ≤ 1 + r A + (r - 1) A²` for `1 ≤ ρ ≤ r ≤ 2`. -/
theorem one_add_rpow_le {A ρ r : ℝ} (hA : 0 ≤ A) (hρ : ρ ≤ r) (hr1 : 1 ≤ r) (hr2 : r ≤ 2) :
    (1 + A) ^ ρ ≤ 1 + (r * A + (r - 1) * A ^ 2) := by
  have h1 : (1 + A) ^ ρ ≤ (1 + A) ^ r :=
    Real.rpow_le_rpow_of_exponent_le (by linarith) hρ
  have h2 : (1 + A) ^ r = (1 + A) * (1 + A) ^ (r - 1) := by
    rw [← Real.rpow_one_add' (by linarith) (by linarith)]
    congr 1
    ring
  have h3 := rpow_one_add_le_one_add_mul_self (s := A) (by linarith) (p := r - 1)
    (by linarith) (by linarith)
  have h4 : (1 + A) * (1 + A) ^ (r - 1) ≤ (1 + A) * (1 + (r - 1) * A) :=
    mul_le_mul_of_nonneg_left h3 (by linarith)
  nlinarith

section Inputs

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]
  {E : (L : ℕ) → ι L → ℝ} {D : Data} {ms3 : Bool} {s : ℝ}

/-- Pressure monotonicity towards the last length, from any even length of the range. -/
theorem press_len (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) {L : ℕ} (hLe : Even L) (h0 : D.n 0 ≤ L)
    (hLN : L ≤ D.N) {β : ℝ} (hβ : 0 < β) :
    partitionFunction E D.N β ^ ((L : ℝ) / D.N) ≤ partitionFunction E L β := by
  obtain ⟨-, -, heven, -⟩ := grid_facts hg
  have hM := (frame_pos hf).1
  have hlast : D.ns.length - 1 < D.ns.length := Nat.sub_lt hM Nat.one_pos
  have h := (hZ β hβ).le_rpow L D.N h0 hLN hLe (heven _ hlast)
  have hL : (0 : ℝ) < L := by exact_mod_cast (n_pos hf hM).trans_le h0
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have hZL := (partitionFunction_pos (E := E) L β).le
  have h2 := Real.rpow_le_rpow (partitionFunction_pos (E := E) D.N β).le h
    (by positivity : (0 : ℝ) ≤ (L : ℝ) / D.N)
  rw [← Real.rpow_mul hZL] at h2
  have e : (D.N : ℝ) / L * ((L : ℝ) / D.N) = 1 := by field_simp
  rwa [e, Real.rpow_one] at h2

/-- The shifted ground energy of every even length of the range is at most zero. -/
theorem ground_add_le_len (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) {L : ℕ} (hLe : Even L) (h0 : D.n 0 ≤ L)
    (hLN : L ≤ D.N) : ground E L + rate E D * L ≤ 0 := by
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have h := ground_le_of_press E (N_pos hf) fun β hβ ↦ press_len hf hg hZ hLe h0 hLN hβ
  have e : (L : ℝ) / D.N * ground E D.N = -(rate E D * L) := by
    rw [rate]
    field_simp
  linarith

/-- **The gap between two grid lengths.** -/
theorem gap_between {cn cd i j L : ℕ} (hc : constsOk = true) (hf : frameOk D = true)
    (hg : gridOk D = true) (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) (hI : Inputs E D ms3 s)
    (hint : interpOk D cn cd i j = true) (hi : i + 1 < D.ns.length) (hLe : Even L)
    (h1 : D.n i ≤ L) (h2 : L ≤ D.n (i + 1)) (hT : TripletFirst (E L)) :
    GapGT (E L) ((cn : ℝ) / cd) := by
  simp only [interpOk, Bool.and_eq_true, decide_eq_true_eq] at hint
  obtain ⟨⟨⟨⟨hj, hcd⟩, hlh⟩, hh2⟩, hlt⟩ := hint
  obtain ⟨m₀, T, h0, hTn, hcard, hTmin⟩ := hT
  have hTne : T.Nonempty := by
    rw [← Finset.card_pos, hcard]
    norm_num
  obtain ⟨t₁, ht₁⟩ := hTne
  refine ⟨m₀, fun m hm ↦ ?_⟩
  have hm1 : E L t₁ ≤ E L m := hTmin t₁ ht₁ m hm
  suffices hgap : E L m₀ + (cn : ℝ) / cd < E L t₁ by linarith
  obtain ⟨hmono, -, heven, -⟩ := grid_facts hg
  have hM := (frame_pos hf).1
  have hlast : D.ns.length - 1 < D.ns.length := Nat.sub_lt hM Nat.one_pos
  have hi' : i < D.ns.length := by omega
  have ht := τ_pos hf hj
  set t := D.τr j with htdef
  set a := rate E D with ha
  have hl : (0 : ℝ) < D.n i := by exact_mod_cast n_pos hf hi'
  have hLpos : (0 : ℝ) < L := lt_of_lt_of_le hl (by exact_mod_cast h1)
  have h0L : D.n 0 ≤ L := (hmono 0 i (Nat.zero_le _) hi').trans h1
  have hLN : L ≤ D.N := h2.trans (hmono (i + 1) _ (by omega) hlast)
  -- the upper bound
  have hA : exp (-(a * D.n i * t)) * partitionFunction E (D.n i) t ≤ 1 + D.Ar i j :=
    le_of_inputs hc hf hg hr hZ hI hi' hj
  have hF1 : 1 ≤ exp (-(a * D.n i * t)) * partitionFunction E (D.n i) t :=
    one_le_shifted hf hg hZ hi' ht
  have hA0 : 0 ≤ D.Ar i j := by linarith
  have hmom := (hZ t ht).le_rpow (D.n i) L (hmono 0 i (Nat.zero_le _) hi') h1 (heven i hi') hLe
  have hZl := partitionFunction_pos (E := E) (D.n i) t
  have hup : exp (-(a * L * t)) * partitionFunction E L t ≤ (1 + D.Ar i j) ^ ((L : ℝ) / D.n i) := by
    calc exp (-(a * L * t)) * partitionFunction E L t
        ≤ exp (-(a * L * t)) * partitionFunction E (D.n i) t ^ ((L : ℝ) / D.n i) :=
          mul_le_mul_of_nonneg_left hmom (exp_pos _).le
      _ = (exp (-(a * D.n i * t)) * partitionFunction E (D.n i) t) ^ ((L : ℝ) / D.n i) := by
          have e : -(a * (D.n i : ℝ) * t) * ((L : ℝ) / D.n i) = -(a * L * t) := by field_simp
          rw [Real.mul_rpow (exp_pos _).le hZl.le, ← Real.exp_mul, e]
      _ ≤ (1 + D.Ar i j) ^ ((L : ℝ) / D.n i) :=
          Real.rpow_le_rpow (mul_pos (exp_pos _) hZl).le hA (by positivity)
  have hr1 : (1 : ℝ) ≤ (D.n (i + 1) : ℝ) / D.n i := by
    rw [le_div_iff₀ hl, one_mul]
    exact_mod_cast hlh
  have hr2 : (D.n (i + 1) : ℝ) / D.n i ≤ 2 := by
    rw [div_le_iff₀ hl]
    exact_mod_cast hh2
  have hρ : (L : ℝ) / D.n i ≤ (D.n (i + 1) : ℝ) / D.n i :=
    div_le_div_of_nonneg_right (by exact_mod_cast h2) hl.le
  have hw := one_add_rpow_le hA0 hρ hr1 hr2
  -- the lower bound
  have hTe : ∀ m ∈ T, E L m = E L t₁ := fun m hm' ↦ le_antisymm
    (hTmin m hm' t₁ (fun h ↦ hTn (h ▸ ht₁))) (hTmin t₁ ht₁ m (fun h ↦ hTn (h ▸ hm')))
  have h3 := add_three_le_sum (E L) hTn hcard hTe t
  have hg0 := ground_add_le_len hf hg hZ hLe h0L hLN
  rw [← ground_eq E h0, ← ha] at hg0
  have hlow : 1 + 3 * exp (-(t * (E L t₁ - E L m₀))) ≤
      exp (-(a * L * t)) * partitionFunction E L t := by
    have hone : 1 ≤ exp (-(a * L * t)) * exp (-(t * E L m₀)) := by
      rw [← Real.exp_add, Real.one_le_exp_iff]
      nlinarith [mul_nonneg ht.le (neg_nonneg.mpr hg0)]
    have hsplit : exp (-(t * E L t₁)) = exp (-(t * E L m₀)) * exp (-(t * (E L t₁ - E L m₀))) := by
      rw [← Real.exp_add]
      exact congrArg exp (by ring)
    calc 1 + 3 * exp (-(t * (E L t₁ - E L m₀)))
        ≤ exp (-(a * L * t)) * exp (-(t * E L m₀)) * (1 + 3 * exp (-(t * (E L t₁ - E L m₀)))) :=
          le_mul_of_one_le_left (by positivity) hone
      _ = exp (-(a * L * t)) * (exp (-(t * E L m₀)) + 3 * exp (-(t * E L t₁))) := by
          rw [hsplit]
          ring
      _ ≤ exp (-(a * L * t)) * partitionFunction E L t :=
          mul_le_mul_of_nonneg_left h3 (exp_pos _).le
  -- the numbers
  have hcdR : (0 : ℝ) < cd := by exact_mod_cast hcd
  have hlo := eNegLo_le_exp_neg hc (p := cn * D.h j) (q := 2 * cd) (by omega)
  have ee : (((cn * D.h j : ℕ) : ℝ)) / ((2 * cd : ℕ) : ℝ) = (cn : ℝ) / cd * t := by
    rw [htdef, Data.τr]
    push_cast
    field_simp
  rw [ee] at hlo
  set lo := eNegLo (cn * D.h j) (2 * cd) with hlodef
  have hnum : (D.n (i + 1) : ℝ) / D.n i * D.Ar i j +
      ((D.n (i + 1) : ℝ) / D.n i - 1) * D.Ar i j ^ 2 <
      3 * ((lo.2 : ℝ) / ((wsc : ℝ) * 10 ^ lo.1)) := by
    have hw' := wsc_pos
    have e1 : (D.n (i + 1) : ℝ) / D.n i * D.Ar i j +
        ((D.n (i + 1) : ℝ) / D.n i - 1) * D.Ar i j ^ 2 =
        ((D.n (i + 1) * (D.a i j).m * 10 ^ (D.a i j).e +
          (D.n (i + 1) - D.n i) * (D.a i j).m * (D.a i j).m : ℕ) : ℝ) /
          ((D.n i * 10 ^ (D.a i j).e * 10 ^ (D.a i j).e : ℕ) : ℝ) := by
      unfold Data.Ar
      rw [Nat.cast_add, Nat.cast_mul, Nat.cast_mul, Nat.cast_mul, Nat.cast_mul, Nat.cast_mul,
        Nat.cast_mul, Nat.cast_sub hlh, Nat.cast_pow, Nat.cast_ofNat]
      field_simp
    have hd : (0 : ℝ) < ((D.n i * 10 ^ (D.a i j).e * 10 ^ (D.a i j).e : ℕ) : ℝ) := by
      exact_mod_cast Nat.mul_pos (Nat.mul_pos (n_pos hf hi') (by positivity)) (by positivity)
    rw [e1, ← mul_div_assoc, div_lt_div_iff₀ hd (mul_pos hw' (by positivity))]
    exact_mod_cast hlt
  have hfin : exp (-(t * (E L t₁ - E L m₀))) < exp (-((cn : ℝ) / cd * t)) := by
    have := hlow.trans (hup.trans hw)
    linarith
  rw [Real.exp_lt_exp] at hfin
  nlinarith

/-- **The gap below the row `top`.** Every even length from the first length of the grid to
the length of row `top` has a gap larger than `cn / cd`, if its first excited level occurs
three times. -/
theorem gap_below {cn cd top : ℕ} {cols : List ℕ} (hc : constsOk = true)
    (hf : frameOk D = true) (hg : gridOk D = true)
    (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) (hI : Inputs E D ms3 s)
    (hint : interpAll D cn cd top cols = true) (htop0 : 0 < top) (htop : top < D.ns.length)
    {L : ℕ} (hLe : Even L) (h1 : D.n 0 ≤ L) (h2 : L ≤ D.n top) (hT : TripletFirst (E L)) :
    GapGT (E L) ((cn : ℝ) / cd) := by
  simp only [interpAll, List.all_eq_true, List.mem_range] at hint
  have key : ∀ k, k ≤ top → L ≤ D.n k → ∃ i, i < k ∧ D.n i ≤ L ∧ L ≤ D.n (i + 1) ∨ L = D.n 0 := by
    intro k
    induction k with
    | zero =>
      intro _ hL
      exact ⟨0, Or.inr (le_antisymm hL h1)⟩
    | succ k ih =>
      intro hk hL
      by_cases hLk : L ≤ D.n k
      · obtain ⟨i, hi⟩ := ih (by omega) hLk
        rcases hi with ⟨hik, hi⟩ | hi
        · exact ⟨i, Or.inl ⟨by omega, hi⟩⟩
        · exact ⟨i, Or.inr hi⟩
      · exact ⟨k, Or.inl ⟨by omega, by omega, hL⟩⟩
  obtain ⟨i, hi⟩ := key top le_rfl h2
  rcases hi with ⟨hik, hi1, hi2⟩ | hi
  · exact gap_between hc hf hg hr hZ hI (hint i hik) (by omega) hLe hi1 hi2 hT
  · subst hi
    exact gap_between hc hf hg hr hZ hI (hint 0 htop0) (by omega) hLe le_rfl
      ((grid_facts hg).1 0 1 (by omega) (by omega)) hT

end Inputs

end Leaderboard.Pressure
