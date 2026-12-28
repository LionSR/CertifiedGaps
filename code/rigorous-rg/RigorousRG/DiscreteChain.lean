import CertifiedGaps.Chain

/-! Scratch check: the doubling chain with the spatial moment bounds assumed only at the
inverse temperatures `β₀ 2^k` (a doubly discrete family `Z(L, M)`). Proofs are those of
`CertifiedGaps.PurityCriterion` and `CertifiedGaps.Chain` with the hypothesis localized. -/

open Filter Finset Real

namespace CertifiedGaps.Discrete

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- The moment inequalities at one inverse temperature. -/
def MomentBoundsAt (E : (L : ℕ) → ι L → ℝ) (n₀ : ℕ) (β : ℝ) : Prop :=
  SpatialMomentBounds (fun L ↦ partitionFunction E L β) n₀

variable (E : (L : ℕ) → ι L → ℝ)

theorem spatialPurity_le_one {n₀ : ℕ} {β : ℝ} (hZ : MomentBoundsAt E n₀ β) {n : ℕ}
    (hn : n₀ ≤ n) (hne : Even n) : spatialPurity E n β ≤ 1 := by
  rw [spatialPurity, div_le_one (pow_pos (partitionFunction_pos E _ _) 2)]
  exact hZ.sq_le n hn hne

theorem one_sub_spatialPurity_two_mul_le {n₀ : ℕ} {β : ℝ} (hZ : MomentBoundsAt E n₀ β) {n : ℕ}
    (hn : n₀ ≤ n) (hne : Even n) :
    1 - spatialPurity E (2 * n) β ≤ squaringDefect (1 - spatialPurity E n β) :=
  one_sub_div_le_squaringDefect (partitionFunction_pos E n β) (partitionFunction_pos E _ β)
    (hZ.squaring n hn hne)

theorem doubling_step {n₀ : ℕ} {β : ℝ} (hZ : MomentBoundsAt E n₀ β)
    (hZ2 : MomentBoundsAt E n₀ (2 * β)) {n : ℕ} (hn : n₀ ≤ n)
    (hne : Even n) {s t s' t' : ℝ} (hs1 : s ≤ 1) (ht1 : t ≤ 1)
    (hs'1 : s' ≤ 1) (hz₁ : couplingDefect s t < 1)
    (hs' : squaringDefect (couplingDefect s t) ≤ s') (hz₂ : couplingDefect t s' < 1)
    (ht' : squaringDefect (couplingDefect t s') ≤ t') (hs : 1 - s ≤ spatialPurity E n β)
    (ht : 1 - t ≤ thermalPurity E (2 * n) β) :
    1 - s' ≤ spatialPurity E (2 * n) (2 * β) ∧ 1 - t' ≤ thermalPurity E (4 * n) (2 * β) := by
  have h1s : 0 ≤ 1 - s := by linarith
  have h1t : 0 ≤ 1 - t := by linarith
  have h1s' : 0 ≤ 1 - s' := by linarith
  have hsn : 1 - couplingDefect s t ≤ spatialPurity E n (2 * β) := by
    have hτn := thermalPurity_le_one E n β
    have hτn0 := thermalPurity_pos E n β
    rw [couplingDefect, sub_sub_cancel, spatialPurity_two_mul, le_div_iff₀ (by positivity)]
    have hsq : (1 - s) ^ 2 ≤ spatialPurity E n β ^ 2 := pow_le_pow_left₀ h1s hs 2
    have hτsq : thermalPurity E n β ^ 2 ≤ 1 := pow_le_one₀ hτn0.le hτn
    have hprod := mul_le_mul ht hsq (by positivity) (thermalPurity_pos E (2 * n) β).le
    have : 0 ≤ (1 - t) * (1 - s) ^ 2 := by positivity
    nlinarith [mul_le_mul_of_nonneg_left hτsq this]
  have hsn1 := spatialPurity_le_one E hZ2 hn hne
  have hsp : 1 - s' ≤ spatialPurity E (2 * n) (2 * β) := by
    have := one_sub_spatialPurity_two_mul_le E hZ2 hn hne
    have := squaringDefect_le_of_le hsn1 hsn hz₁
    linarith
  refine ⟨hsp, ?_⟩
  have hτ4 : 1 - couplingDefect t s' ≤ thermalPurity E (4 * n) β := by
    rw [couplingDefect, sub_sub_cancel, thermalPurity_four_mul,
      le_div_iff₀ (pow_pos (spatialPurity_pos E _ _) 2)]
    have h2n := spatialPurity_le_one E hZ (by omega : n₀ ≤ 2 * n) (by simp)
    have hs2 : spatialPurity E (2 * n) β ^ 2 ≤ 1 :=
      pow_le_one₀ (spatialPurity_pos E _ _).le h2n
    have htsq : (1 - t) ^ 2 ≤ thermalPurity E (2 * n) β ^ 2 := pow_le_pow_left₀ h1t ht 2
    have hprod := mul_le_mul htsq hsp h1s' (by positivity)
    have : 0 ≤ (1 - s') * (1 - t) ^ 2 := by positivity
    nlinarith [mul_le_mul_of_nonneg_left hs2 this]
  have := one_sub_thermalPurity_two_mul_le E (4 * n) β
  have := squaringDefect_le_of_le (thermalPurity_le_one E (4 * n) β) hτ4 hz₂
  linarith

theorem thermalPurity_ge_of_window {n₀ : ℕ} {β : ℝ} (hZ : MomentBoundsAt E n₀ β)
    (hZ2 : MomentBoundsAt E n₀ (2 * β)) {n : ℕ}
    (hn₀n : n₀ ≤ n) (hne : Even n) (hn0 : 0 < n) {s t : ℝ} (hs1 : s ≤ 1)
    (hs : 1 - s ≤ spatialPurity E n β) (ht : 1 - t ≤ thermalPurity E (2 * n) β) {L : ℕ}
    (hnL : n ≤ L) (hL2 : L ≤ 2 * n) (hLe : Even L) :
    1 - couplingDefect s t ≤ thermalPurity E L β := by
  set A := partitionFunction E L β
  set B := partitionFunction E n β
  set C := partitionFunction E L (2 * β)
  set D := partitionFunction E (2 * n) (2 * β)
  have hA := partitionFunction_pos E L β
  have hB := partitionFunction_pos E n β
  have hC := partitionFunction_pos E L (2 * β)
  have hD := partitionFunction_pos E (2 * n) (2 * β)
  set r : ℝ := (L : ℝ) / (2 * n)
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn0
  have hLpos : (0 : ℝ) < L := by exact_mod_cast lt_of_lt_of_le hn0 hnL
  have hr0 : 0 < r := by positivity
  have hr1 : r ≤ 1 := (div_le_one (by positivity)).2 (by exact_mod_cast hL2)
  have hAB : A ≤ B ^ (2 * r) := by
    have := hZ.le_rpow n L hn₀n hnL hne hLe
    convert this using 2; simp only [r]; field_simp
  have hDC : D ≤ C ^ r⁻¹ := by
    have := hZ2.le_rpow L (2 * n) (hn₀n.trans hnL) hL2 hLe (by simp)
    convert this using 2; simp [r]
  have hDr : D ^ r ≤ C := by
    calc D ^ r ≤ (C ^ r⁻¹) ^ r := Real.rpow_le_rpow hD.le hDC hr0.le
      _ = C := Real.rpow_inv_rpow hC.le hr0.ne'
  have hA2 : A ^ 2 ≤ (B ^ 4) ^ r := by
    calc A ^ 2 ≤ (B ^ (2 * r)) ^ 2 := pow_le_pow_left₀ hA.le hAB 2
      _ = (B ^ 4) ^ r := by
        rw [← Real.rpow_mul_natCast hB.le, ← Real.rpow_natCast_mul hB.le]; ring_nf
  set x := D / B ^ 4
  have hx : x = thermalPurity E (2 * n) β * spatialPurity E n β ^ 2 := by
    have := partitionFunction_pos E (2 * n) β
    simp only [x, D, B, thermalPurity, spatialPurity]
    field_simp
  have hx0 : 0 < x := by positivity
  have hx1 : x ≤ 1 := by
    rw [hx]
    have h1 := thermalPurity_le_one E (2 * n) β
    have h2 := spatialPurity_le_one E hZ hn₀n hne
    have h3 := thermalPurity_pos E (2 * n) β
    nlinarith [pow_le_one₀ (n := 2) (spatialPurity_pos E n β).le h2]
  have hxz : 1 - couplingDefect s t ≤ x := by
    rw [hx, couplingDefect, sub_sub_cancel]
    have h1s : 0 ≤ 1 - s := by linarith
    have : (1 - s) ^ 2 ≤ spatialPurity E n β ^ 2 := pow_le_pow_left₀ h1s hs 2
    rcases le_or_gt 0 (1 - t) with h1t | h1t
    · nlinarith [mul_le_mul ht this (by positivity) (thermalPurity_pos E (2 * n) β).le]
    · have : 0 ≤ thermalPurity E (2 * n) β * spatialPurity E n β ^ 2 := by
        have := thermalPurity_pos E (2 * n) β; positivity
      nlinarith [sq_nonneg (1 - s)]
  calc 1 - couplingDefect s t ≤ x := hxz
    _ = x ^ (1 : ℝ) := (Real.rpow_one x).symm
    _ ≤ x ^ r := Real.rpow_le_rpow_of_exponent_ge hx0 hx1 hr1
    _ = D ^ r / (B ^ 4) ^ r := Real.div_rpow hD.le (by positivity) r
    _ ≤ C / A ^ 2 := div_le_div₀ hC.le hDr (by positivity) hA2

theorem doubling_of_coefficient {n₀ : ℕ} {β : ℝ} (hZ : MomentBoundsAt E n₀ β)
    (hZ2 : MomentBoundsAt E n₀ (2 * β)) {n : ℕ} (hn : n₀ ≤ n) (hne : Even n)
    {u C : ℝ} (hu0 : 0 ≤ u) (hu1 : u < 1) (hG : doublingCoefficient u ≤ C)
    (hCu : C * u ≤ 1) (hs : 1 - u ≤ spatialPurity E n β)
    (ht : 1 - u ≤ thermalPurity E (2 * n) β) :
    1 - C * u ^ 2 ≤ spatialPurity E (2 * n) (2 * β) ∧
      1 - C * u ^ 2 ≤ thermalPurity E (4 * n) (2 * β) := by
  have hCu2 : C * u ^ 2 ≤ u := by nlinarith
  have hCu20 : 0 ≤ C * u ^ 2 := by
    have : 0 ≤ doublingCoefficient u := by unfold doublingCoefficient; positivity
    nlinarith [sq_nonneg u]
  have hz : couplingDefect u u = 1 - (1 - u) ^ 3 := by unfold couplingDefect; ring
  have hz1 : couplingDefect u u < 1 := by
    rw [hz]; linarith [pow_pos (by linarith : (0 : ℝ) < 1 - u) 3]
  have hf : squaringDefect (couplingDefect u u) ≤ C * u ^ 2 := by
    rw [squaringDefect_couplingDefect_self hu1]
    exact mul_le_mul_of_nonneg_right hG (sq_nonneg u)
  have hsq : 0 ≤ (1 - u) ^ 2 := sq_nonneg _
  have hz2 : couplingDefect u (C * u ^ 2) ≤ couplingDefect u u := by
    unfold couplingDefect; nlinarith [mul_le_mul_of_nonneg_right hCu2 hsq]
  have hz20 : 0 ≤ couplingDefect u (C * u ^ 2) := by
    have hsq1 : (1 - u) ^ 2 ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
    unfold couplingDefect; nlinarith [mul_nonneg hCu20 hsq]
  exact doubling_step E hZ hZ2 hn hne hu1.le hu1.le (by linarith) hz1 hf (hz2.trans_lt hz1)
    ((squaringDefect_mono hz20 hz2 hz1).trans hf) hs ht

theorem momentBoundsAt_succ {n₀ : ℕ} {β₀ : ℝ} (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k))
    (k : ℕ) : MomentBoundsAt E n₀ (2 * (β₀ * 2 ^ k)) := by
  have := hZ (k + 1)
  rwa [show β₀ * 2 ^ (k + 1) = 2 * (β₀ * 2 ^ k) by ring] at this

theorem purities_ge_coefficientDefect {n₀ : ℕ} (hn₀ : Even n₀)
    {β₀ : ℝ} (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k)) {u₀ C : ℝ} (hu₀ : 0 < u₀)
    (hu₁ : u₀ < 1) (hG : doublingCoefficient u₀ ≤ C) (hr : C * u₀ ≤ 1)
    (hs : 1 - u₀ ≤ spatialPurity E n₀ β₀) (ht : 1 - u₀ ≤ thermalPurity E (2 * n₀) β₀)
    (j : ℕ) :
    1 - coefficientDefect C u₀ j ≤ spatialPurity E (n₀ * 2 ^ j) (β₀ * 2 ^ j) ∧
      1 - coefficientDefect C u₀ j ≤ thermalPurity E (2 * (n₀ * 2 ^ j)) (β₀ * 2 ^ j) := by
  have hC : 0 < C := lt_of_lt_of_le (doublingCoefficient_pos (by linarith)) hG
  induction j with
  | zero =>
    simp only [coefficientDefect, pow_zero, pow_one, mul_one]
    rw [mul_div_cancel_left₀ _ hC.ne']
    exact ⟨hs, ht⟩
  | succ j ih =>
    obtain ⟨hu0, hu⟩ := coefficientDefect_mem hC hu₀ hr j
    have h := doubling_of_coefficient E (hZ j) (momentBoundsAt_succ E hZ j) (n := n₀ * 2 ^ j)
      (Nat.le_mul_of_pos_right _ (by positivity)) (hn₀.mul_right _) hu0.le
      (hu.trans_lt hu₁) ((doublingCoefficient_mono hu hu₁).trans hG)
      ((mul_le_mul_of_nonneg_left hu hC.le).trans hr) ih.1 ih.2
    rw [coefficientDefect_succ hC.ne']
    have e1 : n₀ * 2 ^ (j + 1) = 2 * (n₀ * 2 ^ j) := by ring
    have e2 : 2 * (n₀ * 2 ^ (j + 1)) = 4 * (n₀ * 2 ^ j) := by ring
    have e3 : β₀ * 2 ^ (j + 1) = 2 * (β₀ * 2 ^ j) := by ring
    rw [e1, e3]; rw [e1] at e2; rw [e2]
    exact h

theorem gapGT_of_coefficient {n₀ : ℕ} (hn₀ : 0 < n₀) (hn₀e : Even n₀)
    {β₀ : ℝ} (hβ₀ : 0 < β₀) (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k)) {u₀ C : ℝ}
    (hu₀ : 0 < u₀)
    (hu₁ : u₀ < 1 / 6) (hG : doublingCoefficient u₀ ≤ C) (hr : C * u₀ < 1)
    (hC3 : 3 < C * (1 - 3 * u₀)) (hs : 1 - u₀ ≤ spatialPurity E n₀ β₀)
    (ht : 1 - u₀ ≤ thermalPurity E (2 * n₀) β₀) {L : ℕ} (hL : n₀ ≤ L) (hLe : Even L) :
    GapGT (E L) (log (1 / (C * u₀)) / β₀) := by
  have hC : 0 < C := lt_of_lt_of_le (doublingCoefficient_pos (by linarith)) hG
  obtain ⟨j, hjL, hLj⟩ := exists_dyadic_window hn₀ hL
  obtain ⟨hsj, htj⟩ := purities_ge_coefficientDefect E hn₀e hZ hu₀ (by linarith) hG hr.le
    hs ht j
  set u := coefficientDefect C u₀ j
  obtain ⟨hu0, hu⟩ := coefficientDefect_mem hC hu₀ hr.le j
  have hP := thermalPurity_ge_of_window E (hZ j) (momentBoundsAt_succ E hZ j) (n := n₀ * 2 ^ j)
    (Nat.le_mul_of_pos_right _ (by positivity)) (hn₀e.mul_right _) (by positivity)
    (by linarith) hsj htj hjL hLj hLe
  have hz3 : couplingDefect u u ≤ 3 * u := by
    unfold couplingDefect; nlinarith [sq_nonneg u, mul_nonneg hu0.le (sq_nonneg u)]
  have hz0 : 0 ≤ couplingDefect u u := by
    unfold couplingDefect
    nlinarith [pow_le_one₀ (n := 2) (by linarith : (0 : ℝ) ≤ 1 - u) (by linarith),
      sq_nonneg (1 - u)]
  refine gapGT_of_thermalPurity E L (by positivity) (by linarith) hP ?_
  have hexp : exp (β₀ * 2 ^ j * (log (1 / (C * u₀)) / β₀)) * (C * u) = 1 := by
    rw [show β₀ * 2 ^ j * (log (1 / (C * u₀)) / β₀) = (2 ^ j : ℕ) * log (1 / (C * u₀)) by
        field_simp; push_cast; ring, exp_nat_mul, exp_log (by positivity)]
    simp only [u, coefficientDefect]
    rw [mul_div_cancel₀ _ hC.ne', ← mul_pow]
    rw [one_div_mul_cancel (by positivity), one_pow]
  have hE := exp_pos (β₀ * 2 ^ j * (log (1 / (C * u₀)) / β₀))
  set e := exp (β₀ * 2 ^ j * (log (1 / (C * u₀)) / β₀))
  have h1 : e * couplingDefect u u ≤ 3 / C := by
    rw [le_div_iff₀ hC]
    nlinarith [mul_le_mul_of_nonneg_left hz3 hE.le]
  have h2 : 3 / C < 1 - 3 * u := by
    rw [div_lt_iff₀ hC]; nlinarith
  linarith

theorem gapGT_of_seeds {n₀ : ℕ} (hn₀ : 0 < n₀) (hn₀e : Even n₀)
    {β₀ : ℝ} (hβ₀ : 0 < β₀) (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k)) {ε₀ : ℝ}
    (hε₀ : 0 < ε₀)
    (hε₁ : ε₀ ≤ 1 / 100) (hs : 1 - ε₀ ≤ spatialPurity E n₀ β₀)
    (ht : 1 - ε₀ ≤ thermalPurity E (2 * n₀) β₀) {L : ℕ} (hL : n₀ ≤ L) (hLe : Even L) :
    GapGT (E L) (log (1 / (5 * ε₀)) / β₀) :=
  gapGT_of_coefficient E hn₀ hn₀e hβ₀ hZ hε₀ (by linarith)
    (doublingCoefficient_le_five hε₁) (by linarith) (by linarith) hs ht hL hLe

theorem purities_ge_chain {n₀ : ℕ} (hn₀e : Even n₀) {β₀ : ℝ}
    (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k)) (s t : ℕ → ℝ) (J : ℕ)
    (hrange : ∀ j ≤ J, s j ≤ 1 ∧ t j ≤ 1)
    (hstep : ∀ j < J, couplingDefect (s j) (t j) < 1 ∧
      squaringDefect (couplingDefect (s j) (t j)) ≤ s (j + 1) ∧
      couplingDefect (t j) (s (j + 1)) < 1 ∧
      squaringDefect (couplingDefect (t j) (s (j + 1))) ≤ t (j + 1))
    (hs : 1 - s 0 ≤ spatialPurity E n₀ β₀) (ht : 1 - t 0 ≤ thermalPurity E (2 * n₀) β₀) :
    ∀ j ≤ J, 1 - s j ≤ spatialPurity E (n₀ * 2 ^ j) (β₀ * 2 ^ j) ∧
      1 - t j ≤ thermalPurity E (2 * (n₀ * 2 ^ j)) (β₀ * 2 ^ j) := by
  intro j hj
  induction j with
  | zero => simp only [pow_zero, mul_one]; exact ⟨hs, ht⟩
  | succ j ih =>
    obtain ⟨ihs, iht⟩ := ih (by omega)
    obtain ⟨hz₁, hs', hz₂, ht'⟩ := hstep j (by omega)
    have h := doubling_step E (hZ j) (momentBoundsAt_succ E hZ j) (n := n₀ * 2 ^ j)
      (Nat.le_mul_of_pos_right _ (by positivity))
      (hn₀e.mul_right _) (hrange j (by omega)).1 (hrange j (by omega)).2
      (hrange (j + 1) hj).1 hz₁ hs' hz₂ ht' ihs iht
    have e1 : n₀ * 2 ^ (j + 1) = 2 * (n₀ * 2 ^ j) := by ring
    have e2 : 2 * (n₀ * 2 ^ (j + 1)) = 4 * (n₀ * 2 ^ j) := by ring
    have e3 : β₀ * 2 ^ (j + 1) = 2 * (β₀ * 2 ^ j) := by ring
    rw [e1, e3]; rw [e1] at e2; rw [e2]
    exact h

/-- The chain criterion with the moment inequalities assumed only at `β₀ 2^k`. -/
theorem gapGT_of_chain {n₀ : ℕ} (hn₀ : 0 < n₀) (hn₀e : Even n₀)
    {β₀ : ℝ} (hβ₀ : 0 < β₀) (hZ : ∀ k : ℕ, MomentBoundsAt E n₀ (β₀ * 2 ^ k))
    (s t : ℕ → ℝ) (J : ℕ)
    {r ε : ℝ} (hr : 0 < r) (hrange : ∀ j ≤ J, s j ≤ 1 ∧ t j ≤ 1)
    (hstep : ∀ j < J, couplingDefect (s j) (t j) < 1 ∧
      squaringDefect (couplingDefect (s j) (t j)) ≤ s (j + 1) ∧
      couplingDefect (t j) (s (j + 1)) < 1 ∧
      squaringDefect (couplingDefect (t j) (s (j + 1))) ≤ t (j + 1))
    (hrate : ∀ j < J, r ^ 2 ^ j * couplingDefect (s j) (t j) < 1 - couplingDefect (s j) (t j))
    (hε : 0 < ε) (hε₁ : ε ≤ 1 / 100) (hsJ : s J ≤ ε) (htJ : t J ≤ ε)
    (htail : r ^ 2 ^ J * (5 * ε) ≤ 1)
    (hs : 1 - s 0 ≤ spatialPurity E n₀ β₀) (ht : 1 - t 0 ≤ thermalPurity E (2 * n₀) β₀)
    {L : ℕ} (hL : n₀ ≤ L) (hLe : Even L) : GapGT (E L) (log r / β₀) := by
  have hchain := purities_ge_chain E hn₀e hZ s t J hrange hstep hs ht
  obtain ⟨j, hjL, hLj⟩ := exists_dyadic_window hn₀ hL
  have h2j : (0 : ℝ) < 2 ^ j := by positivity
  rcases lt_or_ge j J with hjJ | hjJ
  · obtain ⟨hsj, htj⟩ := hchain j hjJ.le
    have hP := thermalPurity_ge_of_window E (hZ j) (momentBoundsAt_succ E hZ j) (n := n₀ * 2 ^ j)
      (Nat.le_mul_of_pos_right _ (by positivity)) (hn₀e.mul_right _) (by positivity)
      (hrange j hjJ.le).1 hsj htj hjL hLj hLe
    refine gapGT_of_thermalPurity E L (by positivity) (hstep j hjJ).1 hP ?_
    have : exp (β₀ * 2 ^ j * (log r / β₀)) = r ^ 2 ^ j := by
      rw [show β₀ * 2 ^ j * (log r / β₀) = (2 ^ j : ℕ) * log r by field_simp; push_cast; ring,
        exp_nat_mul, exp_log hr]
    rw [this]
    exact hrate j hjJ
  · obtain ⟨hsJ', htJ'⟩ := hchain J le_rfl
    have hnJ : n₀ * 2 ^ J ≤ L :=
      (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right two_pos hjJ)).trans hjL
    have hZJ : ∀ k : ℕ, MomentBoundsAt E (n₀ * 2 ^ J) (β₀ * 2 ^ J * 2 ^ k) := fun k ↦ by
      have := (hZ (J + k)).mono (Nat.le_mul_of_pos_right (n := n₀) (m := 2 ^ J) (by positivity))
      rwa [show β₀ * 2 ^ (J + k) = β₀ * 2 ^ J * 2 ^ k by ring] at this
    have h := gapGT_of_seeds E (n₀ := n₀ * 2 ^ J) (by positivity) (hn₀e.mul_right _)
      (by positivity : (0 : ℝ) < β₀ * 2 ^ J) hZJ hε hε₁
      (by linarith) (by linarith) hnJ hLe
    refine h.mono ?_
    have h2J : (0 : ℝ) < 2 ^ J := by positivity
    have hpow : r ^ 2 ^ J ≤ 1 / (5 * ε) := by
      rw [le_div_iff₀ (by positivity)]; exact htail
    have hlog : (2 ^ J : ℕ) * log r ≤ log (1 / (5 * ε)) := by
      rw [← log_pow]; exact log_le_log (by positivity) hpow
    rw [div_le_div_iff₀ hβ₀ (by positivity)]
    push_cast at hlog
    nlinarith

end CertifiedGaps.Discrete

/-! ### A doubly discrete family: tori of a classical model -/

namespace CertifiedGaps.Torus

open CertifiedGaps.Discrete

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- `Z(L, M) = ∑ᵢ λᵢ(L)^M`: the trace of the `M`-th power of a transfer matrix with
eigenvalues `lam L`. -/
noncomputable def torusZ (lam : (L : ℕ) → ι L → ℝ) (L M : ℕ) : ℝ := ∑ i, lam L i ^ M

theorem partitionFunction_neg_log (lam : (L : ℕ) → ι L → ℝ) (hlam : ∀ L i, 0 < lam L i)
    (L M : ℕ) : partitionFunction (fun L i ↦ -log (lam L i)) L (M : ℝ) = torusZ lam L M := by
  unfold partitionFunction torusZ
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [mul_neg, neg_neg, ← log_pow, exp_log (pow_pos (hlam L i) M)]

/-- **Candidate theorem (abstract form).** `lam L` are the (positive) eigenvalues of the row
transfer matrix of width `L`; for every height `M` of the form `M₀ 2^k`, the function
`L ↦ Z(L, M)` has the moment form (it is `Tr S_M^L` for the real symmetric column transfer
matrix `S_M`). A certified chain from the seeds `Z(2L₀, M₀)/Z(L₀, M₀)² ≥ 1 - s 0` and
`Z(2L₀, 2M₀)/Z(2L₀, M₀)² ≥ 1 - t 0` gives, for every even `L ≥ L₀`, a simple largest
eigenvalue and `log λ₀(L) - log λᵢ(L) > log r / M₀` for all other `i`. -/
theorem massGT_of_chain (lam : (L : ℕ) → ι L → ℝ) (hlam : ∀ L i, 0 < lam L i)
    {L₀ M₀ : ℕ} (hL₀ : 0 < L₀) (hL₀e : Even L₀) (hM₀ : 0 < M₀)
    (hmom : ∀ k : ℕ, HasMomentForm (fun L ↦ torusZ lam L (M₀ * 2 ^ k)) L₀)
    (s t : ℕ → ℝ) (J : ℕ) {r ε : ℝ} (hr : 0 < r) (hrange : ∀ j ≤ J, s j ≤ 1 ∧ t j ≤ 1)
    (hstep : ∀ j < J, couplingDefect (s j) (t j) < 1 ∧
      squaringDefect (couplingDefect (s j) (t j)) ≤ s (j + 1) ∧
      couplingDefect (t j) (s (j + 1)) < 1 ∧
      squaringDefect (couplingDefect (t j) (s (j + 1))) ≤ t (j + 1))
    (hrate : ∀ j < J, r ^ 2 ^ j * couplingDefect (s j) (t j) < 1 - couplingDefect (s j) (t j))
    (hε : 0 < ε) (hε₁ : ε ≤ 1 / 100) (hsJ : s J ≤ ε) (htJ : t J ≤ ε)
    (htail : r ^ 2 ^ J * (5 * ε) ≤ 1)
    (hs : 1 - s 0 ≤ torusZ lam (2 * L₀) M₀ / torusZ lam L₀ M₀ ^ 2)
    (ht : 1 - t 0 ≤ torusZ lam (2 * L₀) (2 * M₀) / torusZ lam (2 * L₀) M₀ ^ 2)
    {L : ℕ} (hL : L₀ ≤ L) (hLe : Even L) :
    GapGT (fun i ↦ -log (lam L i)) (log r / M₀) := by
  set E : (L : ℕ) → ι L → ℝ := fun L i ↦ -log (lam L i)
  have hpf : ∀ L M : ℕ, partitionFunction E L (M : ℝ) = torusZ lam L M :=
    partitionFunction_neg_log lam hlam
  have hZ : ∀ k : ℕ, MomentBoundsAt E L₀ ((M₀ : ℝ) * 2 ^ k) := fun k ↦ by
    have h := (hmom k).spatialMomentBounds hL₀
    unfold MomentBoundsAt
    have e : (fun L ↦ partitionFunction E L ((M₀ : ℝ) * 2 ^ k)) =
        fun L ↦ torusZ lam L (M₀ * 2 ^ k) := by
      funext L
      rw [← hpf L (M₀ * 2 ^ k)]; push_cast; rfl
    rw [e]; exact h
  have hs' : 1 - s 0 ≤ spatialPurity E L₀ (M₀ : ℝ) := by
    unfold spatialPurity; rw [hpf, hpf]; exact hs
  have ht' : 1 - t 0 ≤ thermalPurity E (2 * L₀) (M₀ : ℝ) := by
    unfold thermalPurity
    rw [show (2 : ℝ) * (M₀ : ℝ) = ((2 * M₀ : ℕ) : ℝ) by push_cast; ring, hpf, hpf]; exact ht
  exact Discrete.gapGT_of_chain E hL₀ hL₀e (by exact_mod_cast hM₀) hZ s t J hr hrange hstep
    hrate hε hε₁ hsJ htJ htail hs' ht' hL hLe

end CertifiedGaps.Torus

#print axioms CertifiedGaps.Torus.massGT_of_chain
