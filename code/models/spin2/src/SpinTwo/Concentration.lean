import SpinTwo.Bounds

/-! Convex concentration for a capped list of weights (Section VII). -/
namespace SpinTwo

open Real Finset

theorem factor {p b : ℝ} (hp : 1 ≤ p) : b ^ (p-1) * b = b ^ p :=
  if e : b = 0 then by simp [e, zero_rpow (zero_lt_one.trans_le hp).ne']
  else by rw [← rpow_add_one e, sub_add_cancel]

theorem massPower {p b : ℝ} (hp : 1 ≤ p) (s : Finset ℕ) (z : ℕ → ℝ)
    (hz : ∀ i, 0 ≤ z i) (h : ∀ i ∈ s, z i ≤ b) :
    ∑ i ∈ s, z i ^ p ≤ b ^ (p - 1) * ∑ i ∈ s, z i :=
  (sum_le_sum (fun i hi => (factor (b := z i) hp).symm.trans_le
    (mul_le_mul_of_nonneg_right (rpow_le_rpow (hz i) (h i hi) (sub_nonneg.mpr hp))
      (hz i)))).trans_eq (mul_sum _ _ _).symm

theorem pairPower {p d x c : ℝ} (hp : 1 ≤ p) (hd : 0 ≤ d) (hl : d ≤ x) (hu : x ≤ c) :
    x ^ p + (c + d - x) ^ p ≤ c ^ p + d ^ p :=
  if h : c = d then by simp [h, le_antisymm (hu.trans_eq h) hl]
  else
    have hc := hd.trans (hl.trans hu)
    have hcd := sub_pos.mpr (lt_of_le_of_ne (hl.trans hu) (Ne.symm h))
    let a := (x-d)/(c-d)
    let b := (c-x)/(c-d)
    have ha : 0 ≤ a := div_nonneg (sub_nonneg.mpr hl) hcd.le
    have hb : 0 ≤ b := div_nonneg (sub_nonneg.mpr hu) hcd.le
    have hab : a+b=1 := by unfold a b; field_simp; ring
    have hx : a*c+b*d=x := by unfold a b; field_simp; ring
    have hy : a*d+b*c=c+d-x := by unfold a b; field_simp; ring
    have h₁ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr hc) (Set.mem_Ici.mpr hd) ha hb hab
    have h₂ := (convexOn_rpow hp).2 (Set.mem_Ici.mpr hd) (Set.mem_Ici.mpr hc) ha hb hab
    by
      simp only [smul_eq_mul, hx, hy] at h₁ h₂
      linarith [congrArg (fun r => r * (c ^ p + d ^ p)) hab]

theorem capped {p d c : ℝ} (hp : 1 ≤ p) (hd : 0 ≤ d) (hc : d ≤ c)
    (s : Finset ℕ) (z : ℕ → ℝ) (hz : ∀ i, 0 ≤ z i)
    (hcap : ∀ i, z i ≤ c) (hs : ∑ i ∈ s, z i ≤ c + d) :
    ∑ i ∈ s, z i ^ p ≤ c ^ p + d ^ p :=
  if h : ∀ i ∈ s, z i ≤ d then
    calc
      _ ≤ d ^ (p-1) * (c+d) := (massPower hp s z hz h).trans
        (mul_le_mul_of_nonneg_left hs (rpow_nonneg hd _))
      _ ≤ c ^ (p-1) * c + d ^ (p-1) * d := (mul_add _ _ _).trans_le
        (add_le_add (mul_le_mul_of_nonneg_right
          (rpow_le_rpow hd hc (sub_nonneg.mpr hp)) (hd.trans hc)) le_rfl)
      _ = _ := by rw [factor hp, factor hp]
  else
    have hex : ∃ i ∈ s, d < z i := by push Not at h; exact h
    let ⟨i,hi,hi'⟩ := hex
    have hr : ∑ k ∈ s.erase i, z k ≤ c+d-z i :=
      le_sub_iff_add_le.mpr ((sum_erase_add _ z hi).trans_le hs)
    have hr' := (sum_nonneg (s := s.erase i) (fun k _ => hz k)).trans hr
    have hrest := (massPower hp (s.erase i) z hz (fun k hk =>
      (single_le_sum (f := z) (fun l _ => hz l) hk).trans hr)).trans
        ((mul_le_mul_of_nonneg_left hr (rpow_nonneg hr' _)).trans_eq (factor hp))
    (sum_erase_add _ (fun k => z k ^ p) hi).symm.trans_le
      ((add_le_add hrest le_rfl).trans ((add_comm _ _).trans_le
        (pairPower hp hd hi'.le (hcap i))))

end SpinTwo
