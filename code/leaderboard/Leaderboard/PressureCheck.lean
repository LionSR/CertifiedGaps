/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureDefs
import Leaderboard.PressureComparison
import Leaderboard.FixedEnclosure

/-!
# Soundness of the integer checker

A successful run of the checker of `Leaderboard.PressureDefs` gives a certificate
`Leaderboard.Pressure.Cert` for the real data it encodes (`cert_of_checks`): lengths `n i`, inverse
temperatures `h j / 2`, rates as fractions, the table `A i j = m / 10 ^ e`, and the trial sums
`band t us = ∑ 6 e^{-t u}`.

The exponentials are those of `Leaderboard.FixedEnclosure`. A power with a rational exponent is
compared through logarithms (`powOk_sound`), with `log 10` and `log 3` enclosed by `constsOk`.
-/

namespace Leaderboard.Pressure

open Real

/-! ### Fixed-point exponentials -/

theorem wsc_eq : wsc = wscale := rfl

theorem wsc_posN : 0 < wsc := by unfold wsc; positivity

theorem wsc_pos : (0 : ℝ) < wsc := by exact_mod_cast wsc_posN

theorem loA_eq (p q k a : ℕ) : loA p q k a = loAux p q k a := by
  induction k generalizing a with
  | zero => rfl
  | succ k ih => simp only [loA, loAux, ih, wsc_eq]

theorem hiA_eq (p q k a : ℕ) : hiA p q k a = hiAux p q k a := by
  induction k generalizing a with
  | zero => rfl
  | succ k ih => simp only [hiA, hiAux, ih, wsc_eq]

theorem eLo_eq (neg : Bool) (p q : ℕ) : eLo neg p q = expLoN neg p q := by
  simp only [eLo, expLoN, loA_eq, hiA_eq, wsc_eq]

theorem eHi_eq (neg : Bool) (p q : ℕ) : eHi neg p q = expHiN neg p q := by
  simp only [eHi, expHiN, loA_eq, hiA_eq, wsc_eq]

theorem eLo_pos_le {p q : ℕ} (hq : 0 < q) : (eLo false p q : ℝ) ≤ wsc * exp ((p : ℝ) / q) := by
  have := expLoN_le false p q hq
  simpa [eLo_eq, sgnExp, wsc_eq] using this

theorem le_eHi_pos {p q : ℕ} (hq : 0 < q) (hp : p ≤ 40 * q) :
    wsc * exp ((p : ℝ) / q) ≤ (eHi false p q : ℝ) := by
  have := le_expHiN false p q hq (fun _ ↦ hp)
  simpa [eHi_eq, sgnExp, wsc_eq] using this

theorem eLo_neg_le {p q : ℕ} (hq : 0 < q) :
    (eLo true p q : ℝ) ≤ wsc * exp (-((p : ℝ) / q)) := by
  have := expLoN_le true p q hq
  simpa [eLo_eq, sgnExp, wsc_eq] using this

theorem le_eHi_neg {p q : ℕ} (hq : 0 < q) :
    wsc * exp (-((p : ℝ) / q)) ≤ (eHi true p q : ℝ) := by
  have := le_expHiN true p q hq (fun h ↦ by simp at h)
  simpa [eHi_eq, sgnExp, wsc_eq] using this

theorem div_le_log {p c : ℕ} (hc : 0 < c) (hp : p ≤ 40 * wsc) (h : eHi false p wsc ≤ c * wsc) :
    (p : ℝ) / wsc ≤ log c := by
  have hw := wsc_pos
  have hcR : (0 : ℝ) < c := by exact_mod_cast hc
  rw [Real.le_log_iff_exp_le hcR]
  have h1 := le_eHi_pos (p := p) wsc_posN hp
  have h2 : (eHi false p wsc : ℝ) ≤ c * wsc := by exact_mod_cast h
  have h3 : exp ((p : ℝ) / wsc) * wsc ≤ c * wsc := by linarith
  exact le_of_mul_le_mul_right h3 hw

theorem log_le_div {p c : ℕ} (hc : 0 < c) (h : c * wsc ≤ eLo false p wsc) :
    log c ≤ (p : ℝ) / wsc := by
  have hw := wsc_pos
  have hcR : (0 : ℝ) < c := by exact_mod_cast hc
  rw [Real.log_le_iff_le_exp hcR]
  have h1 := eLo_pos_le (p := p) wsc_posN
  have h2 : (c : ℝ) * wsc ≤ (eLo false p wsc : ℝ) := by exact_mod_cast h
  have h3 : (c : ℝ) * wsc ≤ exp ((p : ℝ) / wsc) * wsc := by linarith
  exact le_of_mul_le_mul_right h3 hw

/-- The enclosures of `log 10` and `log 3`. -/
theorem consts (hc : constsOk = true) :
    (ln10Lo : ℝ) / wsc ≤ log 10 ∧ log 10 ≤ (ln10Hi : ℝ) / wsc ∧ (ln3Lo : ℝ) / wsc ≤ log 3 := by
  simp only [constsOk, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨h1, h2⟩, h3⟩ := hc
  have e10 : ((10 : ℕ) : ℝ) = 10 := Nat.cast_ofNat
  have e3 : ((3 : ℕ) : ℝ) = 3 := Nat.cast_ofNat
  have H1 := div_le_log (c := 10) (by norm_num) (Nat.le_of_ble_eq_true rfl) h1
  have H2 := log_le_div (c := 10) (by norm_num) h2
  have H3 := div_le_log (c := 3) (by norm_num) (Nat.le_of_ble_eq_true rfl) h3
  rw [e10] at H1 H2
  rw [e3] at H3
  exact ⟨H1, H2, H3⟩

/-- The enclosures of `e^{p/q} - 1`. -/
theorem em1_bounds {p q : ℕ} (h : em1Ok p q = true) :
    0 < (em1Lo p q).2 ∧ 0 < (em1Hi p q).2 ∧
      ((em1Lo p q).1 : ℝ) / (em1Lo p q).2 ≤ exp ((p : ℝ) / q) - 1 ∧
      exp ((p : ℝ) / q) - 1 ≤ ((em1Hi p q).1 : ℝ) / (em1Hi p q).2 := by
  simp only [em1Ok, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hq, hp⟩ := h
  have hqR : (0 : ℝ) < q := by exact_mod_cast hq
  have hpR : (0 : ℝ) ≤ p := by positivity
  have hz0 : 0 ≤ (p : ℝ) / q := by positivity
  have hw := wsc_pos
  by_cases hs : p * 1000000000 ≤ q
  · simp only [em1Lo, em1Hi, ite_eq_left hs]
    have hz : (p : ℝ) / q ≤ 1 := by
      rw [div_le_one hqR]
      have : (p : ℝ) * 1000000000 ≤ q := by exact_mod_cast hs
      nlinarith
    refine ⟨hq, Nat.mul_pos hq hq, ?_, ?_⟩
    · have := Real.add_one_le_exp ((p : ℝ) / q)
      linarith
    · have h1 := Real.abs_exp_sub_one_sub_id_le (x := (p : ℝ) / q)
        (by rw [abs_of_nonneg hz0]; exact hz)
      have h2 := (abs_le.mp h1).2
      have e : (((p * (q + p) : ℕ) : ℝ)) / ((q * q : ℕ) : ℝ) = (p : ℝ) / q + ((p : ℝ) / q) ^ 2 := by
        push_cast
        field_simp
      rw [e]
      linarith
  · simp only [em1Lo, em1Hi, ite_eq_right hs]
    refine ⟨wsc_posN, wsc_posN, ?_, ?_⟩
    · have h1 := eLo_pos_le (p := p) hq
      rw [div_le_iff₀ hw]
      have h3 : ((eLo false p q - wsc : ℕ) : ℝ) ≤ max ((eLo false p q : ℝ) - wsc) 0 := by
        rcases Nat.le_total wsc (eLo false p q) with h | h
        · rw [Nat.cast_sub h]
          exact le_max_left _ _
        · rw [Nat.sub_eq_zero_of_le h]
          simp
      have h4 : max ((eLo false p q : ℝ) - wsc) 0 ≤ (exp ((p : ℝ) / q) - 1) * wsc := by
        apply max_le
        · nlinarith
        · have := Real.add_one_le_exp ((p : ℝ) / q)
          nlinarith
      linarith
    · have h1 := le_eHi_pos (p := p) hq (by omega)
      rw [le_div_iff₀ hw]
      have h3 : (eHi false p q : ℝ) - wsc ≤ ((eHi false p q - wsc : ℕ) : ℝ) := by
        have h5 : eHi false p q ≤ (eHi false p q - wsc) + wsc := by omega
        have h6 : (eHi false p q : ℝ) ≤ ((eHi false p q - wsc : ℕ) : ℝ) + wsc := by
          exact_mod_cast h5
        linarith
      nlinarith

theorem p10_cast (k : ℕ) : (p10 k : ℝ) = 10 ^ k := by
  unfold p10
  rw [Nat.cast_pow, Nat.cast_ofNat]

theorem bandW_cast : (bandW : ℝ) = (wsc : ℝ) * 10 ^ bandExp := by
  unfold bandW
  rw [Nat.cast_mul, p10_cast]

theorem bandW_pos : 0 < bandW := by
  have h : (0 : ℝ) < bandW := by
    rw [bandW_cast]
    exact mul_pos wsc_pos (pow_pos (by norm_num) _)
  exact_mod_cast h

/-! ### Logarithms through witnesses -/

theorem leExp_sound {N D : ℕ} {k : ℤ} {l : ℕ} (h : leExp N D k l = true) (hD : 0 < D) :
    (N : ℝ) / D ≤ (10 : ℝ) ^ k * exp ((l : ℝ) / wsc) := by
  have hw := wsc_pos
  have hD' : (0 : ℝ) < D := by exact_mod_cast hD
  have he := eLo_pos_le (p := l) wsc_posN
  rw [div_le_iff₀ hD']
  cases k with
  | ofNat a =>
    simp only [leExp, decide_eq_true_eq] at h
    have h' : (N : ℝ) * wsc ≤ D * 10 ^ a * eLo false l wsc := by exact_mod_cast h
    have e : (10 : ℝ) ^ (Int.ofNat a) = 10 ^ a := by simp
    rw [e]
    have h2 : (D : ℝ) * 10 ^ a * eLo false l wsc ≤ D * 10 ^ a * (wsc * exp ((l : ℝ) / wsc)) :=
      mul_le_mul_of_nonneg_left he (by positivity)
    have h3 : (N : ℝ) * wsc ≤ 10 ^ a * exp ((l : ℝ) / wsc) * D * wsc := by
      calc (N : ℝ) * wsc ≤ D * 10 ^ a * (wsc * exp ((l : ℝ) / wsc)) := h'.trans h2
        _ = _ := by ring
    exact le_of_mul_le_mul_right h3 hw
  | negSucc a =>
    simp only [leExp, decide_eq_true_eq] at h
    have h' : (N : ℝ) * 10 ^ (a + 1) * wsc ≤ D * eLo false l wsc := by exact_mod_cast h
    rw [zpow_negSucc]
    have h10 : (0 : ℝ) < 10 ^ (a + 1) := by positivity
    have h2 : (D : ℝ) * eLo false l wsc ≤ D * (wsc * exp ((l : ℝ) / wsc)) :=
      mul_le_mul_of_nonneg_left he hD'.le
    have h3 : (N : ℝ) * (10 ^ (a + 1) * wsc) ≤
        ((10 ^ (a + 1) : ℝ))⁻¹ * exp ((l : ℝ) / wsc) * D * (10 ^ (a + 1) * wsc) := by
      calc (N : ℝ) * (10 ^ (a + 1) * wsc) = N * 10 ^ (a + 1) * wsc := by ring
        _ ≤ D * (wsc * exp ((l : ℝ) / wsc)) := h'.trans h2
        _ = _ := by field_simp
    exact le_of_mul_le_mul_right h3 (by positivity)

theorem geExp_sound {N D : ℕ} {k : ℤ} {l : ℕ} (h : geExp N D k l = true) (hD : 0 < D) :
    (10 : ℝ) ^ k * exp ((l : ℝ) / wsc) ≤ (N : ℝ) / D := by
  have hw := wsc_pos
  have hD' : (0 : ℝ) < D := by exact_mod_cast hD
  simp only [geExp, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨hl, h⟩ := h
  have he := le_eHi_pos (p := l) wsc_posN hl
  rw [le_div_iff₀ hD']
  cases k with
  | ofNat a =>
    simp only [decide_eq_true_eq] at h
    have h' : (D : ℝ) * 10 ^ a * eHi false l wsc ≤ N * wsc := by exact_mod_cast h
    have e : (10 : ℝ) ^ (Int.ofNat a) = 10 ^ a := by simp
    rw [e]
    have h2 : (D : ℝ) * 10 ^ a * (wsc * exp ((l : ℝ) / wsc)) ≤ D * 10 ^ a * eHi false l wsc :=
      mul_le_mul_of_nonneg_left he (by positivity)
    have h3 : 10 ^ a * exp ((l : ℝ) / wsc) * D * wsc ≤ (N : ℝ) * wsc := by
      calc 10 ^ a * exp ((l : ℝ) / wsc) * D * wsc = D * 10 ^ a * (wsc * exp ((l : ℝ) / wsc)) := by
            ring
        _ ≤ _ := h2.trans h'
    exact le_of_mul_le_mul_right h3 hw
  | negSucc a =>
    simp only [decide_eq_true_eq] at h
    have h' : (D : ℝ) * eHi false l wsc ≤ N * 10 ^ (a + 1) * wsc := by exact_mod_cast h
    rw [zpow_negSucc]
    have h10 : (0 : ℝ) < 10 ^ (a + 1) := by positivity
    have h2 : (D : ℝ) * (wsc * exp ((l : ℝ) / wsc)) ≤ D * eHi false l wsc :=
      mul_le_mul_of_nonneg_left he hD'.le
    have h3 : ((10 ^ (a + 1) : ℝ))⁻¹ * exp ((l : ℝ) / wsc) * D * (10 ^ (a + 1) * wsc) ≤
        (N : ℝ) * (10 ^ (a + 1) * wsc) := by
      calc ((10 ^ (a + 1) : ℝ))⁻¹ * exp ((l : ℝ) / wsc) * D * (10 ^ (a + 1) * wsc) =
            D * (wsc * exp ((l : ℝ) / wsc)) := by field_simp
        _ ≤ N * 10 ^ (a + 1) * wsc := h2.trans h'
        _ = _ := by ring
    exact le_of_mul_le_mul_right h3 (by positivity)

theorem log_ten_zpow_mul_exp (k : ℤ) (y : ℝ) : log ((10 : ℝ) ^ k * exp y) = k * log 10 + y := by
  rw [Real.log_mul (zpow_ne_zero _ (by norm_num)) (exp_ne_zero _), Real.log_zpow, Real.log_exp]

theorem log_le_logHi (hc : constsOk = true) (k : ℤ) (l : ℕ) :
    (k : ℝ) * log 10 + (l : ℝ) / wsc ≤ (logHi k l : ℝ) / wsc := by
  obtain ⟨h1, h2, -⟩ := consts hc
  have hw := wsc_pos
  rw [div_le_iff₀ hw] at h1
  rw [le_div_iff₀ hw] at h2
  rw [le_div_iff₀ hw]
  unfold logHi
  split_ifs with hk
  · have hk' : (0 : ℝ) ≤ k := by exact_mod_cast hk
    push_cast
    have := mul_le_mul_of_nonneg_left h2 hk'
    have e : ((k : ℝ) * log 10 + (l : ℝ) / wsc) * wsc = k * (log 10 * wsc) + l := by
      field_simp
    rw [e]
    linarith
  · have hk' : (k : ℝ) ≤ 0 := by
      have : k ≤ 0 := by omega
      exact_mod_cast this
    push_cast
    have := mul_le_mul_of_nonpos_left h1 hk'
    have e : ((k : ℝ) * log 10 + (l : ℝ) / wsc) * wsc = k * (log 10 * wsc) + l := by
      field_simp
    rw [e]
    linarith

theorem logLo_le_log (hc : constsOk = true) (k : ℤ) (l : ℕ) :
    (logLo k l : ℝ) / wsc ≤ (k : ℝ) * log 10 + (l : ℝ) / wsc := by
  obtain ⟨h1, h2, -⟩ := consts hc
  have hw := wsc_pos
  rw [div_le_iff₀ hw] at h1
  rw [le_div_iff₀ hw] at h2
  rw [div_le_iff₀ hw]
  unfold logLo
  split_ifs with hk
  · have hk' : (0 : ℝ) ≤ k := by exact_mod_cast hk
    push_cast
    have := mul_le_mul_of_nonneg_left h1 hk'
    have e : ((k : ℝ) * log 10 + (l : ℝ) / wsc) * wsc = k * (log 10 * wsc) + l := by
      field_simp
    rw [e]
    linarith
  · have hk' : (k : ℝ) ≤ 0 := by
      have : k ≤ 0 := by omega
      exact_mod_cast this
    push_cast
    have := mul_le_mul_of_nonpos_left h2 hk'
    have e : ((k : ℝ) * log 10 + (l : ℝ) / wsc) * wsc = k * (log 10 * wsc) + l := by
      field_simp
    rw [e]
    linarith

/-- The multiplicity encoded by a flag. -/
noncomputable def mult (three : Bool) : ℝ := if three then 3 else 1

theorem mult_pos (three : Bool) : 0 < mult three := by
  unfold mult
  split_ifs <;> norm_num

/-- **The power check.** `m (u₊ / m) ^ (rn / rd) ≤ v`. -/
theorem powOk_sound (hc : constsOk = true) {three : Bool} {uN vN : ℤ} {uD vD rn rd : ℕ}
    {ku kv : ℤ} {lu lv : ℕ} (h : powOk three uN uD vN vD rn rd ku lu kv lv = true) :
    0 < rd ∧ rd ≤ rn ∧ 0 < uD ∧ 0 < vD ∧
      mult three * (max ((uN : ℝ) / uD) 0 / mult three) ^ ((rn : ℝ) / rd) ≤ (vN : ℝ) / vD := by
  simp only [powOk, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨hv, hrd⟩, hrn⟩, huD⟩, hvD⟩, hcase⟩ := h
  refine ⟨hrd, hrn, huD, hvD, ?_⟩
  have hw := wsc_pos
  have hm := mult_pos three
  have hrdR : (0 : ℝ) < rd := by exact_mod_cast hrd
  have hrnR : (rd : ℝ) ≤ rn := by exact_mod_cast hrn
  have huDR : (0 : ℝ) < uD := by exact_mod_cast huD
  have hvDR : (0 : ℝ) < vD := by exact_mod_cast hvD
  have hr1 : 1 ≤ (rn : ℝ) / rd := by rw [le_div_iff₀ hrdR]; linarith
  have hv0 : 0 ≤ (vN : ℝ) / vD := div_nonneg (by exact_mod_cast hv) hvDR.le
  by_cases hu : uN ≤ 0
  · have hu' : (uN : ℝ) / uD ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by exact_mod_cast hu) huDR.le
    rw [max_eq_right hu', zero_div, Real.zero_rpow (by linarith), mul_zero]
    exact hv0
  rcases hcase with hcase | hcase
  · exact absurd hcase hu
  obtain ⟨⟨hle, hge⟩, hI⟩ := hcase
  have hupos : 0 < uN := by omega
  have huc : ((uN.toNat : ℕ) : ℝ) = (uN : ℝ) := by
    rw [← Int.cast_natCast, Int.toNat_of_nonneg hupos.le]
  have hvc : ((vN.toNat : ℕ) : ℝ) = (vN : ℝ) := by
    rw [← Int.cast_natCast, Int.toNat_of_nonneg hv]
  have hU := leExp_sound hle huD
  have hV := geExp_sound hge hvD
  rw [huc] at hU
  rw [hvc] at hV
  set u := (uN : ℝ) / uD with hudef
  set r := (rn : ℝ) / rd with hrdef
  have hu0 : 0 < u := div_pos (by exact_mod_cast hupos) huDR
  rw [max_eq_left hu0.le]
  -- logarithms
  have hlogu : log u ≤ (logHi ku lu : ℝ) / wsc :=
    (Real.log_le_log hu0 hU).trans (by rw [log_ten_zpow_mul_exp]; exact log_le_logHi hc ku lu)
  have hVpos : 0 < (10 : ℝ) ^ kv * exp ((lv : ℝ) / wsc) :=
    mul_pos (zpow_pos (by norm_num) _) (exp_pos _)
  have hlogV : (logLo kv lv : ℝ) / wsc ≤ log ((10 : ℝ) ^ kv * exp ((lv : ℝ) / wsc)) := by
    rw [log_ten_zpow_mul_exp]
    exact logLo_le_log hc kv lv
  -- the constant `lm ≤ log m`
  set lm : ℝ := if three then (ln3Lo : ℝ) / wsc else 0 with hlm
  have hlm' : lm ≤ log (mult three) := by
    rw [hlm]
    unfold mult
    split_ifs
    · exact (consts hc).2.2
    · simp
  have hIR : ((rd : ℝ) - rn) * (lm * wsc) + rn * (logHi ku lu : ℝ) ≤ rd * (logLo kv lv : ℝ) := by
    have e : lm * wsc = ((if three then (ln3Lo : ℤ) else 0 : ℤ) : ℝ) := by
      rw [hlm]
      split_ifs
      · push_cast
        field_simp
      · simp
    rw [e]
    exact_mod_cast hI
  have hkey : log (mult three) + (log u - log (mult three)) * r ≤
      log ((10 : ℝ) ^ kv * exp ((lv : ℝ) / wsc)) := by
    refine le_trans ?_ hlogV
    have h1 : log (mult three) + (log u - log (mult three)) * r =
        (1 - r) * log (mult three) + r * log u := by ring
    rw [h1]
    have h2 : (1 - r) * log (mult three) ≤ (1 - r) * lm :=
      mul_le_mul_of_nonpos_left hlm' (by linarith)
    have h3 : r * log u ≤ r * ((logHi ku lu : ℝ) / wsc) :=
      mul_le_mul_of_nonneg_left hlogu (by linarith)
    have h4 : (1 - r) * lm + r * ((logHi ku lu : ℝ) / wsc) ≤ (logLo kv lv : ℝ) / wsc := by
      rw [le_div_iff₀ hw, hrdef]
      have e : ((1 - (rn : ℝ) / rd) * lm + (rn : ℝ) / rd * ((logHi ku lu : ℝ) / wsc)) * wsc =
          (((rd : ℝ) - rn) * (lm * wsc) + rn * (logHi ku lu : ℝ)) / rd := by
        field_simp
      rw [e, div_le_iff₀ hrdR]
      linarith
    linarith
  have hdm : 0 < u / mult three := div_pos hu0 hm
  calc mult three * (u / mult three) ^ r
      = exp (log (mult three) + (log u - log (mult three)) * r) := by
        rw [Real.rpow_def_of_pos hdm, Real.log_div hu0.ne' hm.ne', Real.exp_add,
          Real.exp_log hm]
    _ ≤ exp (log ((10 : ℝ) ^ kv * exp ((lv : ℝ) / wsc))) := Real.exp_le_exp.mpr hkey
    _ = (10 : ℝ) ^ kv * exp ((lv : ℝ) / wsc) := Real.exp_log hVpos
    _ ≤ (vN : ℝ) / vD := hV

/-- A move follows from its power check and one-sided replacements. -/
theorem move_le {m r u u' v E A : ℝ} (hm : 0 < m) (hr : 0 ≤ r)
    (h : m * (max u 0 / m) ^ r ≤ v) (hu : u' ≤ u) (hv : v ≤ A - E) :
    E + m * (max u' 0 / m) ^ r ≤ A := by
  have h1 : max u' 0 / m ≤ max u 0 / m :=
    div_le_div_of_nonneg_right (max_le_max hu le_rfl) hm.le
  have h2 := Real.rpow_le_rpow (div_nonneg (le_max_right _ _) hm.le) h1 hr
  have h3 := mul_le_mul_of_nonneg_left h2 hm.le
  linarith

/-! ### Trial sums -/

/-- The sum `∑ 6 e^{-t u}` over the trial energies `u = u.1 / u.2`. -/
noncomputable def band (t : ℝ) (us : List (ℕ × ℕ)) : ℝ :=
  (us.map fun u ↦ 6 * exp (-(t * ((u.1 : ℝ) / u.2)))).sum

theorem band_nonneg (t : ℝ) (us : List (ℕ × ℕ)) : 0 ≤ band t us := by
  unfold band
  apply List.sum_nonneg
  intro x hx
  obtain ⟨u, -, rfl⟩ := List.mem_map.mp hx
  positivity

theorem bandLo_le {h : ℕ} {us : List (ℕ × ℕ)} (hus : ∀ u ∈ us, 0 < u.2) :
    (bandLo h us : ℝ) / wsc ≤ band ((h : ℝ) / 2) us := by
  have hw := wsc_pos
  induction us with
  | nil => simp [bandLo, band]
  | cons u us ih =>
    have ih' := ih fun v hv ↦ hus v (List.mem_cons_of_mem _ hv)
    have hu2 := hus u List.mem_cons_self
    have hu2R : (0 : ℝ) < u.2 := by exact_mod_cast hu2
    unfold bandLo band at *
    simp only [List.map_cons, List.sum_cons]
    have h1 := eLo_neg_le (p := h * u.1) (q := 2 * u.2) (by omega)
    have e : (((h * u.1 : ℕ) : ℝ)) / ((2 * u.2 : ℕ) : ℝ) = (h : ℝ) / 2 * ((u.1 : ℝ) / u.2) := by
      push_cast
      field_simp
    rw [e] at h1
    rw [Nat.cast_add, add_div]
    have h2 : ((6 * eLo true (h * u.1) (2 * u.2) : ℕ) : ℝ) / wsc ≤
        6 * exp (-((h : ℝ) / 2 * ((u.1 : ℝ) / u.2))) := by
      rw [div_le_iff₀ hw, Nat.cast_mul, Nat.cast_ofNat]
      linarith
    linarith

theorem exp_neg_le_eNegHi (hc : constsOk = true) {p q : ℕ} (hq : 0 < q) :
    exp (-((p : ℝ) / q)) ≤
      ((eNegHi p q).2 * p10 (bandExp - (eNegHi p q).1) : ℕ) / ((wsc : ℝ) * 10 ^ bandExp) := by
  obtain ⟨-, h10, -⟩ := consts hc
  have hw := wsc_pos
  have hqR : (0 : ℝ) < q := by exact_mod_cast hq
  have hL : 0 < q * ln10Hi := Nat.mul_pos hq (by unfold ln10Hi; norm_num)
  set k := p * wsc / (q * ln10Hi) with hk
  have hkle : k * (q * ln10Hi) ≤ p * wsc := Nat.div_mul_le_self _ _
  set c := eHi true (p * wsc - k * (q * ln10Hi)) (q * wsc) with hcdef
  have hpair : eNegHi p q = (k, c) := rfl
  rw [hpair]
  simp only
  have hf := le_eHi_neg (p := p * wsc - k * (q * ln10Hi)) (q := q * wsc)
    (Nat.mul_pos hq wsc_posN)
  rw [← hcdef] at hf
  have e : (((p * wsc - k * (q * ln10Hi) : ℕ) : ℝ)) / ((q * wsc : ℕ) : ℝ) =
      (p : ℝ) / q - k * ((ln10Hi : ℝ) / wsc) := by
    rw [Nat.cast_sub hkle]
    push_cast
    field_simp
  rw [e] at hf
  -- e^{-p/q} = e^{-f} e^{-k ln10Hi / wsc} ≤ e^{-f} 10^{-k}
  have h1 : exp (-((p : ℝ) / q)) ≤
      exp (-((p : ℝ) / q - k * ((ln10Hi : ℝ) / wsc))) * ((10 : ℝ) ^ k)⁻¹ := by
    have e2 : -((p : ℝ) / q) = -((p : ℝ) / q - k * ((ln10Hi : ℝ) / wsc)) +
        -(k * ((ln10Hi : ℝ) / wsc)) := by ring
    rw [e2, Real.exp_add]
    apply mul_le_mul_of_nonneg_left _ (exp_pos _).le
    have h3 : exp (-(k * ((ln10Hi : ℝ) / wsc))) ≤ exp (-(k * log 10)) := by
      apply Real.exp_le_exp.mpr
      have : (k : ℝ) * log 10 ≤ k * ((ln10Hi : ℝ) / wsc) :=
        mul_le_mul_of_nonneg_left h10 (by positivity)
      linarith
    have h4 : exp (-(k * log 10)) = ((10 : ℝ) ^ k)⁻¹ := by
      rw [Real.exp_neg, Real.exp_nat_mul, Real.exp_log (by norm_num)]
    rw [← h4]
    exact h3
  have h10k : (0 : ℝ) < 10 ^ k := by positivity
  have h2 : exp (-((p : ℝ) / q - k * ((ln10Hi : ℝ) / wsc))) * ((10 : ℝ) ^ k)⁻¹ ≤
      (c : ℝ) / wsc * ((10 : ℝ) ^ k)⁻¹ := by
    apply mul_le_mul_of_nonneg_right _ (inv_pos.mpr h10k).le
    rw [le_div_iff₀ hw]
    linarith
  have hpow : (10 : ℝ) ^ bandExp ≤ 10 ^ (bandExp - k) * 10 ^ k := by
    rw [← pow_add]
    exact pow_le_pow_right₀ (by norm_num) (by omega)
  have h3 : (c : ℝ) / wsc * ((10 : ℝ) ^ k)⁻¹ ≤
      ((c * p10 (bandExp - k) : ℕ) : ℝ) / ((wsc : ℝ) * 10 ^ bandExp) := by
    rw [Nat.cast_mul, p10_cast]
    rw [le_div_iff₀ (by positivity)]
    have hc0 : (0 : ℝ) ≤ c := by positivity
    calc (c : ℝ) / wsc * ((10 : ℝ) ^ k)⁻¹ * ((wsc : ℝ) * 10 ^ bandExp)
        = c * ((10 : ℝ) ^ k)⁻¹ * 10 ^ bandExp := by field_simp
      _ ≤ c * ((10 : ℝ) ^ k)⁻¹ * (10 ^ (bandExp - k) * 10 ^ k) :=
          mul_le_mul_of_nonneg_left hpow (mul_nonneg hc0 (inv_pos.mpr h10k).le)
      _ = c * 10 ^ (bandExp - k) := by field_simp
  exact h1.trans (h2.trans h3)

theorem band_le_bandHi (hc : constsOk = true) {h : ℕ} {us : List (ℕ × ℕ)}
    (hus : ∀ u ∈ us, 0 < u.2) :
    band ((h : ℝ) / 2) us ≤ (bandHi h us : ℝ) / ((wsc : ℝ) * 10 ^ bandExp) := by
  have hw := wsc_pos
  induction us with
  | nil => simp [bandHi, band]
  | cons u us ih =>
    have ih' := ih fun v hv ↦ hus v (List.mem_cons_of_mem _ hv)
    have hu2 := hus u List.mem_cons_self
    have hu2R : (0 : ℝ) < u.2 := by exact_mod_cast hu2
    unfold bandHi band at *
    simp only [List.map_cons, List.sum_cons]
    have h1 := exp_neg_le_eNegHi hc (p := h * u.1) (q := 2 * u.2) (by omega)
    have e : (((h * u.1 : ℕ) : ℝ)) / ((2 * u.2 : ℕ) : ℝ) = (h : ℝ) / 2 * ((u.1 : ℝ) / u.2) := by
      push_cast
      field_simp
    rw [e] at h1
    rw [Nat.cast_add, add_div]
    have h2 : 6 * exp (-((h : ℝ) / 2 * ((u.1 : ℝ) / u.2))) ≤
        ((6 * ((eNegHi (h * u.1) (2 * u.2)).2 *
          p10 (bandExp - (eNegHi (h * u.1) (2 * u.2)).1)) : ℕ) : ℝ) /
          ((wsc : ℝ) * 10 ^ bandExp) := by
      rw [Nat.cast_mul, mul_div_assoc]
      exact mul_le_mul_of_nonneg_left h1 (by norm_num)
    linarith

/-! ### The real data of a certificate -/

namespace Data

variable (D : Data)

/-- The length `n i`. -/
noncomputable def νr (i : ℕ) : ℝ := D.n i

/-- The inverse temperature `h j / 2`. -/
noncomputable def τr (j : ℕ) : ℝ := (D.h j : ℝ) / 2

/-- The thermal rate of length `i`. -/
noncomputable def xr (i : ℕ) : ℝ := ((D.x i).1 : ℝ) / (D.x i).2

/-- The pressure rate of the inverse temperature `j`. -/
noncomputable def yr (j : ℕ) : ℝ := ((D.y j).1 : ℝ) / (D.y j).2

/-- The bound `A i j` on the excess of the shifted trace. -/
noncomputable def Ar (i j : ℕ) : ℝ := ((D.a i j).m : ℝ) / 10 ^ (D.a i j).e

end Data

theorem exponent_eq {a b n h : ℕ} :
    ((a * n * h : ℕ) : ℝ) / ((2 * b : ℕ) : ℝ) = (a : ℝ) / b * n * ((h : ℝ) / 2) := by
  push_cast
  by_cases hb : (b : ℝ) = 0
  · simp [hb]
  · field_simp

theorem timeOk_sound (hc : constsOk = true) {D : Data} {i j : ℕ} (h : timeOk D i j = true) :
    (D.st i j).pred < j ∧ exp (D.xr i * D.νr i * D.τr j) - 1 +
      3 * (max (D.Ar i (D.st i j).pred - (exp (D.xr i * D.νr i * D.τr (D.st i j).pred) - 1)) 0 /
        3) ^ (D.τr j / D.τr (D.st i j).pred) ≤ D.Ar i j := by
  simp only [timeOk, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨hk, hj1⟩, hk1⟩, hp⟩ := h
  refine ⟨hk, ?_⟩
  set k := (D.st i j).pred with hkdef
  obtain ⟨-, hhi2, -, hhi⟩ := em1_bounds hj1
  obtain ⟨hlo2, -, hlo, -⟩ := em1_bounds hk1
  rw [exponent_eq] at hhi hlo
  obtain ⟨hrd, hrn, -, -, hpow⟩ := powOk_sound hc hp
  set hi := em1Hi ((D.x i).1 * D.n i * D.h j) (2 * (D.x i).2) with hhidef
  set lo := em1Lo ((D.x i).1 * D.n i * D.h k) (2 * (D.x i).2) with hlodef
  have hlo2R : (0 : ℝ) < lo.2 := by exact_mod_cast hlo2
  have hhi2R : (0 : ℝ) < hi.2 := by exact_mod_cast hhi2
  have hrdR : (0 : ℝ) < D.h k := by exact_mod_cast hrd
  have eu : (((((D.a i k).m * lo.2 : ℕ) : ℤ) - ((lo.1 * 10 ^ (D.a i k).e : ℕ) : ℤ) : ℤ) : ℝ) /
      ((10 ^ (D.a i k).e * lo.2 : ℕ) : ℝ) = D.Ar i k - (lo.1 : ℝ) / lo.2 := by
    unfold Data.Ar
    push_cast
    field_simp
  have ev : (((((D.a i j).m * hi.2 : ℕ) : ℤ) - ((hi.1 * 10 ^ (D.a i j).e : ℕ) : ℤ) : ℤ) : ℝ) /
      ((10 ^ (D.a i j).e * hi.2 : ℕ) : ℝ) = D.Ar i j - (hi.1 : ℝ) / hi.2 := by
    unfold Data.Ar
    push_cast
    field_simp
  rw [eu, ev] at hpow
  have er : D.τr j / D.τr k = (D.h j : ℝ) / D.h k := by
    unfold Data.τr
    field_simp
  rw [er]
  have hpow' : (3 : ℝ) * (max (D.Ar i k - (lo.1 : ℝ) / lo.2) 0 / 3) ^ ((D.h j : ℝ) / D.h k) ≤
      D.Ar i j - (hi.1 : ℝ) / hi.2 := by
    simpa [mult] using hpow
  exact move_le (by norm_num) (by positivity) hpow'
    (by unfold Data.xr Data.νr Data.τr; linarith)
    (by unfold Data.xr Data.νr Data.τr; linarith)

theorem spaceOk_sound (hc : constsOk = true) {ms3 : Bool} {D : Data} {i j : ℕ}
    (h : spaceOk ms3 D i j = true) :
    (D.st i j).pred < i ∧ exp (D.yr j * D.νr i * D.τr j) - 1 +
      mult ms3 * (max (D.Ar (D.st i j).pred j -
        (exp (D.yr j * D.νr (D.st i j).pred * D.τr j) - 1)) 0 / mult ms3) ^
          (D.νr i / D.νr (D.st i j).pred) ≤ D.Ar i j := by
  simp only [spaceOk, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨hk, hj1⟩, hk1⟩, hp⟩ := h
  refine ⟨hk, ?_⟩
  set k := (D.st i j).pred with hkdef
  obtain ⟨-, hhi2, -, hhi⟩ := em1_bounds hj1
  obtain ⟨hlo2, -, hlo, -⟩ := em1_bounds hk1
  rw [exponent_eq] at hhi hlo
  obtain ⟨hrd, hrn, -, -, hpow⟩ := powOk_sound hc hp
  set hi := em1Hi ((D.y j).1 * D.n i * D.h j) (2 * (D.y j).2) with hhidef
  set lo := em1Lo ((D.y j).1 * D.n k * D.h j) (2 * (D.y j).2) with hlodef
  have hlo2R : (0 : ℝ) < lo.2 := by exact_mod_cast hlo2
  have hhi2R : (0 : ℝ) < hi.2 := by exact_mod_cast hhi2
  have hrdR : (0 : ℝ) < D.n k := by exact_mod_cast hrd
  have eu : (((((D.a k j).m * lo.2 : ℕ) : ℤ) - ((lo.1 * 10 ^ (D.a k j).e : ℕ) : ℤ) : ℤ) : ℝ) /
      ((10 ^ (D.a k j).e * lo.2 : ℕ) : ℝ) = D.Ar k j - (lo.1 : ℝ) / lo.2 := by
    unfold Data.Ar
    push_cast
    field_simp
  have ev : (((((D.a i j).m * hi.2 : ℕ) : ℤ) - ((hi.1 * 10 ^ (D.a i j).e : ℕ) : ℤ) : ℤ) : ℝ) /
      ((10 ^ (D.a i j).e * hi.2 : ℕ) : ℝ) = D.Ar i j - (hi.1 : ℝ) / hi.2 := by
    unfold Data.Ar
    push_cast
    field_simp
  rw [eu, ev] at hpow
  exact move_le (mult_pos ms3) (by unfold Data.νr; positivity) hpow
    (by unfold Data.yr Data.νr Data.τr; linarith)
    (by unfold Data.yr Data.νr Data.τr; linarith)

/-- The arithmetic of a trial move, for arbitrary integers. -/
theorem trial_arith {m0 e0 mj ej bl bh l1 l2 h1 h2 w W : ℕ} {r B0 Bj E0 Ej : ℝ}
    (hw : 0 < w) (hW : 0 < W) (hl2 : 0 < l2) (hh2 : 0 < h2) (hr : 0 ≤ r)
    (hpow : mult true * (max ((((((m0 * w * l2 : ℕ) : ℤ) - ((bl * 10 ^ e0 * l2 : ℕ) : ℤ) -
      ((l1 * 10 ^ e0 * w : ℕ) : ℤ) : ℤ)) : ℝ) / ((10 ^ e0 * w * l2 : ℕ) : ℝ)) 0 / mult true) ^ r ≤
      ((((((mj * h2 * W : ℕ) : ℤ) - ((h1 * 10 ^ ej * W : ℕ) : ℤ) -
        ((bh * 10 ^ ej * h2 : ℕ) : ℤ) : ℤ)) : ℝ) / ((10 ^ ej * h2 * W : ℕ) : ℝ)))
    (hbl : (bl : ℝ) / w ≤ B0) (hbh : Bj ≤ (bh : ℝ) / W) (hlo : (l1 : ℝ) / l2 ≤ E0)
    (hhi : Ej ≤ (h1 : ℝ) / h2) :
    Ej + 3 * (max ((m0 : ℝ) / 10 ^ e0 - B0 - E0) 0 / 3) ^ r + Bj ≤ (mj : ℝ) / 10 ^ ej := by
  have hwR : (0 : ℝ) < w := by exact_mod_cast hw
  have hWR : (0 : ℝ) < W := by exact_mod_cast hW
  have hl2R : (0 : ℝ) < l2 := by exact_mod_cast hl2
  have hh2R : (0 : ℝ) < h2 := by exact_mod_cast hh2
  have eu : ((((((m0 * w * l2 : ℕ) : ℤ) - ((bl * 10 ^ e0 * l2 : ℕ) : ℤ) -
      ((l1 * 10 ^ e0 * w : ℕ) : ℤ) : ℤ)) : ℝ) / ((10 ^ e0 * w * l2 : ℕ) : ℝ)) =
      (m0 : ℝ) / 10 ^ e0 - (bl : ℝ) / w - (l1 : ℝ) / l2 := by
    push_cast
    field_simp
  have ev : ((((((mj * h2 * W : ℕ) : ℤ) - ((h1 * 10 ^ ej * W : ℕ) : ℤ) -
      ((bh * 10 ^ ej * h2 : ℕ) : ℤ) : ℤ)) : ℝ) / ((10 ^ ej * h2 * W : ℕ) : ℝ)) =
      (mj : ℝ) / 10 ^ ej - (h1 : ℝ) / h2 - (bh : ℝ) / W := by
    push_cast
    field_simp
  rw [eu, ev] at hpow
  have e3 : mult true = 3 := by simp [mult]
  rw [e3] at hpow
  have := move_le (E := Ej + Bj) (A := (mj : ℝ) / 10 ^ ej)
    (u' := (m0 : ℝ) / 10 ^ e0 - B0 - E0) (by norm_num : (0 : ℝ) < 3) hr hpow
    (by linarith) (by linarith)
  linarith

theorem band_le_bandHi' (hc : constsOk = true) {h : ℕ} {us : List (ℕ × ℕ)}
    (hus : ∀ u ∈ us, 0 < u.2) :
    band ((h : ℝ) / 2) us ≤ (bandHi h us : ℝ) / (bandW : ℝ) := by
  rw [bandW_cast]
  exact band_le_bandHi hc hus

theorem trialOk_sound (hc : constsOk = true) {D : Data} {i j : ℕ} (h : trialOk D i j = true) :
    D.u i ≠ [] ∧ exp (D.xr i * D.νr i * D.τr j) - 1 +
      3 * (max (D.Ar i 0 - band (D.τr 0) (D.u i) -
        (exp (D.xr i * D.νr i * D.τr 0) - 1)) 0 / 3) ^ (D.τr j / D.τr 0) +
      band (D.τr j) (D.u i) ≤ D.Ar i j := by
  simp only [trialOk, Bool.and_eq_true, decide_eq_true_eq, Bool.not_eq_true',
    List.isEmpty_eq_false_iff, List.all_eq_true] at h
  obtain ⟨⟨⟨⟨hne, hus⟩, hj1⟩, hk1⟩, hp⟩ := h
  refine ⟨hne, ?_⟩
  obtain ⟨-, hhi2, -, hhi⟩ := em1_bounds hj1
  obtain ⟨hlo2, -, hlo, -⟩ := em1_bounds hk1
  rw [exponent_eq] at hhi hlo
  obtain ⟨hrd, hrn, -, -, hpow⟩ := powOk_sound hc hp
  have hrdR : (0 : ℝ) < D.h 0 := by exact_mod_cast hrd
  have er : D.τr j / D.τr 0 = (D.h j : ℝ) / D.h 0 := by
    unfold Data.τr
    field_simp
  rw [er]
  exact trial_arith wsc_posN bandW_pos hlo2 hhi2 (by positivity) hpow
    (bandLo_le (h := D.h 0) hus) (band_le_bandHi' hc (h := D.h j) hus) hlo hhi

/-! ### From the checks to a certificate -/

theorem frame_pos {D : Data} (hf : frameOk D = true) :
    0 < D.ns.length ∧ 0 < D.hs.length ∧ (D.x (D.ns.length - 1)).1 = 0 ∧
      (∀ i, i < D.ns.length → 0 < D.n i ∧ 0 < (D.x i).2) ∧
      (∀ j, j < D.hs.length → 0 < D.h j ∧ 0 < (D.y j).2) ∧
      (∀ i, i < D.ns.length - 1 → thermalOk D i = true) ∧
      (∀ j, j < D.hs.length → spatialOk D j = true) := by
  simp only [frameOk, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range] at hf
  obtain ⟨⟨⟨⟨⟨⟨h1, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩, h7⟩ := hf
  exact ⟨h1, h2, h3, h4, h5, h6, h7⟩

theorem strict_of_em1 {D : Data} {i j p q : ℕ} {z : ℝ} (hok : em1Ok p q = true)
    (hz : (p : ℝ) / q = z)
    (hlt : (D.a i j).m * (em1Lo p q).2 < (em1Lo p q).1 * 10 ^ (D.a i j).e) :
    1 + D.Ar i j < exp z := by
  obtain ⟨hlo2, -, hlo, -⟩ := em1_bounds hok
  rw [hz] at hlo
  have hlo2R : (0 : ℝ) < (em1Lo p q).2 := by exact_mod_cast hlo2
  have h1 : ((D.a i j).m : ℝ) * (em1Lo p q).2 < (em1Lo p q).1 * 10 ^ (D.a i j).e := by
    exact_mod_cast hlt
  have h2 : D.Ar i j < ((em1Lo p q).1 : ℝ) / (em1Lo p q).2 := by
    unfold Data.Ar
    rw [div_lt_div_iff₀ (by positivity) hlo2R]
    exact h1
  linarith

/-- **Soundness of the checker.** The checks give a certificate for the encoded real data: time
moves with multiplicity 3, space moves with multiplicity 3 (`ms3`) or 1, trial moves at the
lengths with a nonempty list of trial energies. -/
theorem cert_of_checks {ms3 : Bool} {D : Data} (hc : constsOk = true) (hf : frameOk D = true)
    (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true) :
    Cert (fun i : Fin D.ns.length ↦ D.νr i) (fun j : Fin D.hs.length ↦ D.τr j)
      ⟨D.ns.length - 1, Nat.sub_lt (frame_pos hf).1 Nat.one_pos⟩ ⟨0, (frame_pos hf).2.1⟩
      3 (mult ms3) (fun i ↦ D.u i ≠ []) (fun i ↦ D.Ar i 0)
      (fun i ↦ band (D.τr 0) (D.u i)) (fun i j ↦ band (D.τr j) (D.u i))
      (fun i ↦ D.xr i) (fun j ↦ D.yr j) (fun i j ↦ D.Ar i j) := by
  obtain ⟨hM, hK, hx, hn, hh, hth, hsp⟩ := frame_pos hf
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [Data.xr, hx]
    simp
  · intro j
    exact Fin.mk_le_of_le_val (Nat.zero_le _)
  · intro i j
    exact band_nonneg _ _
  · intro i
    exact le_rfl
  · intro i j hj
    have hj0 : 0 < j.val := hj
    have hrow := hr i i.isLt
    simp only [rowOk, List.all_eq_true, List.mem_range, Bool.or_eq_true, beq_iff_eq] at hrow
    have hstep := (hrow j j.isLt).resolve_left hj0.ne'
    unfold stepOk at hstep
    split at hstep
    · obtain ⟨hk, h⟩ := timeOk_sound hc hstep
      exact Or.inl ⟨⟨(D.st i j).pred, hk.trans j.isLt⟩, hk, h⟩
    · obtain ⟨hne, h⟩ := trialOk_sound hc hstep
      exact Or.inr (Or.inl ⟨hne, h⟩)
    · obtain ⟨hk, h⟩ := spaceOk_sound hc hstep
      exact Or.inr (Or.inr ⟨⟨(D.st i j).pred, hk.trans i.isLt⟩, hk, h⟩)
    · exact absurd hstep (by simp)
  · intro i hi
    have hi' : i.val < D.ns.length - 1 := by
      have h1 : i.val ≠ D.ns.length - 1 := fun h ↦ hi (Fin.ext h)
      have := i.isLt
      omega
    have h := hth i hi'
    simp only [thermalOk, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨hj, hok⟩, hlt⟩ := h
    exact ⟨⟨D.tw.getD i 0, hj⟩, strict_of_em1 hok exponent_eq hlt⟩
  · intro j
    have h := hsp j j.isLt
    simp only [spatialOk, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨hi, hok⟩, hlt⟩ := h
    exact ⟨⟨D.sw.getD j 0, hi⟩, strict_of_em1 hok exponent_eq hlt⟩

theorem νr_pos {D : Data} (hf : frameOk D = true) (i : Fin D.ns.length) : 0 < D.νr i := by
  have := ((frame_pos hf).2.2.2.1 i i.isLt).1
  unfold Data.νr
  exact_mod_cast this

theorem τr_pos {D : Data} (hf : frameOk D = true) (j : Fin D.hs.length) : 0 < D.τr j := by
  have := ((frame_pos hf).2.2.2.2.1 j j.isLt).1
  unfold Data.τr
  have h : (0 : ℝ) < D.h j := by exact_mod_cast this
  positivity

end Leaderboard.Pressure
