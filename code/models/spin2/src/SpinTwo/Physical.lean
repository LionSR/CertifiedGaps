import SpinTwo.Criterion
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

/-! Quantitative interfaces with the finite trials and the physical spectrum. -/
noncomputable section
namespace SpinTwo

open Real

/-- The shift used in the finite propagation. -/
def kappa : ℝ := 4.761248

/-- Recover the two inputs at the limiting shift a from the ceilings in Appendix A.
The weak bound exp x ≥ 1 + x suffices at both temperatures. -/
theorem shiftBound {a b u v x y : ℝ} (ha : 4.76124820 ≤ a) (hb : 0 ≤ b)
    (hx : x ≤ u) (hv : 0 ≤ v)
    (eq : x = y * exp ((a - kappa)*256*b))
    (h : u ≤ v * (1 + 0.00000020*256*b)) : y ≤ v :=
  have h₁ : 1 + 0.00000020*256*b ≤ exp ((a-kappa)*256*b) :=
    have hd : 0.00000020*256 ≤ (a-kappa)*256 := by unfold kappa; linarith
    le_trans (by linarith [mul_le_mul_of_nonneg_right hd hb]) (add_one_le_exp _)
  le_of_mul_le_mul_right (eq.symm.trans_le
    (hx.trans (h.trans (mul_le_mul_of_nonneg_left h₁ hv)))) (exp_pos _)

/-- Numerical part of the twist estimate, given the transverse bond norm √22. -/
theorem twistCost {l : ℝ} (hl : 0 < l) :
    l * (1 - cos (π/l)) * √22 ≤ 24/l :=
  have h₁ : 1 - cos (π/l) ≤ (π/l)^2/2 := by
    linarith [one_sub_sq_div_two_le_cos (x := π/l)]
  have h₂ : √22 ≤ (4.7:ℝ) := (sqrt_le_iff.mpr ⟨by norm_num, by norm_num⟩)
  have h₃ : π^2 * √22 / 2 ≤ 24 :=
    have he := mul_le_mul (pow_le_pow_left₀ pi_pos.le pi_lt_d2.le 2) h₂
      (sqrt_nonneg _) (by norm_num)
    by linarith
  calc
    _ ≤ l * ((π/l)^2/2) * √22 :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h₁ hl.le) (sqrt_nonneg _)
    _ = (π^2 * √22 / 2)/l := by field_simp
    _ ≤ _ := div_le_div_of_nonneg_right h₃ hl.le


def boltzmann (a : ℝ) (L : ℕ) (E t : ℝ) := exp (-t * (E + a*L))

/-- The ground state and either a second singlet or a twisted quartet of weight six.
The two Boltzmann contributions must be counted separately, even at degeneracy. -/
def Weights (F : ℕ → ℝ → ℝ) (a : ℝ) (L : ℕ) (e₀ e₁ : ℝ) : Prop :=
  e₀ + a*L ≤ 0 ∧
  ((∀ t > 0, boltzmann a L e₀ t + boltzmann a L e₁ t ≤ F L t) ∨
    ∃ e', e' ≤ e₁ + L * (1 - cos (π/L)) * √22 ∧
      ∀ t > 0, boltzmann a L e₀ t + 6 * boltzmann a L e' t ≤ F L t)

theorem Weights.detect {F : ℕ → ℝ → ℝ} {a e₀ e₁ : ℝ} {L : ℕ}
    (h : Weights F a L e₀ e₁) (hl : 0 < (L:ℝ)) : Detected F L (e₁ - e₀) :=
  have ground (t : ℝ) (ht : 0 < t) : 1 ≤ boltzmann a L e₀ t :=
    one_le_exp_iff.mpr (mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.mpr ht.le) h.1)
  have lower (e x t : ℝ) (ht : 0 < t) (hx : e + a*L ≤ x) :
      exp (-t*x) ≤ boltzmann a L e t :=
    exp_le_exp.mpr (mul_le_mul_of_nonpos_left hx (neg_nonpos.mpr ht.le))
  h.2.elim
    (fun hs => Or.inl fun t ht =>
      le_sub_iff_add_le'.mpr ((add_le_add (ground t ht)
        (lower e₁ _ t ht (by linarith [h.1]))).trans (hs t ht)))
    (fun hc =>
      let ⟨e,he,hs⟩ := hc
      Or.inr fun t ht =>
        have hx : e+a*L ≤ e₁-e₀+24/L := by linarith [h.1, twistCost hl]
        le_sub_iff_add_le'.mpr ((add_le_add (ground t ht)
          (mul_le_mul_of_nonneg_left (lower e _ t ht hx) (by norm_num))).trans (hs t ht)))


/-- Paper V with the rounded inputs used by the Julia Appendix A replay.
G is the trace at κ, F at the limiting shift a. The spin-chain realization,
the two trial bounds and the lower bound on a are still external obligations. -/
theorem gapFromTrials {F G : ℕ → ℝ → ℝ} {a : ℝ} {R : Grid}
    (laws : Projected F R) (bulk : 4.76124820 ≤ a)
    (shift : ∀ t > 0, G 256 t = F 256 t * exp ((a - kappa)*256*t))
    (trial32 : G 256 32 ≤ 1.3588458) (trial72 : G 256 72 ≤ 1.0717603)
    (E₀ E₁ : ℕ → ℝ)
    (physical : ∀ L, Even L → 512 ≤ L → Weights F a L (E₀ L) (E₁ L))
    (L : ℕ) (even : Even L) (size : 512 ≤ L) : 1 / 100 ≤ E₁ L - E₀ L :=
  projectedGap laws
    (shiftBound bulk (by norm_num) trial72 (by norm_num) (shift 72 (by norm_num)) (by norm_num))
    (shiftBound bulk (by norm_num) trial32 (by norm_num) (shift 32 (by norm_num)) (by norm_num))
    E₀ E₁ (fun l he hn => (physical l he hn).detect
      (by exact_mod_cast (show 0 < l by omega))) L even size

#print axioms gapFromTrials

end SpinTwo
