/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.SpinTwoHeisenberg.Hamiltonian
public import CertifiedGaps.Seed.Limits

/-! # The finite trace bounds at the limiting shift -/

@[expose] public section

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

open Real

/-- Shift the four-trace expression by c per site. -/
def F (c : ℝ) (L : ℕ) (t : ℝ) : ℝ := shiftedTrace t c L (projectedTrace L t)

/-- The shift used in the finite propagation. -/
def kappa : ℝ := 4.761248

/-- Recover the two inputs at the limiting shift a from the ceilings in Appendix A.
The weak bound exp x ≥ 1 + x suffices at both temperatures. -/
theorem shiftBound {a b u v x y : ℝ} (ha : 4.76124820 ≤ a) (hb : 0 ≤ b)
    (hx : x ≤ u) (hv : 0 ≤ v)
    (eq : x = y * exp ((a - kappa) * 256 * b))
    (h : u ≤ v * (1 + 0.00000020 * 256 * b)) : y ≤ v :=
  have h₁ : 1 + 0.00000020 * 256 * b ≤ exp ((a - kappa) * 256 * b) :=
    have hd : 0.00000020 * 256 ≤ (a - kappa) * 256 := by unfold kappa; linarith
    le_trans (by linarith [mul_le_mul_of_nonneg_right hd hb]) (add_one_le_exp _)
  le_of_mul_le_mul_right (eq.symm.trans_le
    (hx.trans (h.trans (mul_le_mul_of_nonneg_left h₁ hv)))) (exp_pos _)

/-- The trial enclosures imply both starting values of the comparison. -/
theorem trialBounds {a : ℝ} (bulk : 4.76124820 ≤ a)
    (trial32 : F kappa 256 32 ≤ 1.3588458) (trial72 : F kappa 256 72 ≤ 1.0717603) :
    F a 256 32 ≤ 1.36 ∧ F a 256 72 ≤ 1.068 :=
  have shift (t : ℝ) : F kappa 256 t = F a 256 t * exp ((a - kappa) * 256 * t) := by
    simpa only [F, Nat.cast_ofNat] using shiftedTrace_change t kappa a 256 (projectedTrace 256 t)
  ⟨shiftBound bulk (by norm_num) trial32 (by norm_num) (shift 32) (by norm_num),
   shiftBound bulk (by norm_num) trial72 (by norm_num) (shift 72) (by norm_num)⟩

end CertifiedGaps.SpinTwoHeisenberg
