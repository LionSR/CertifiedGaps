/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Leaderboard.Records.SpinOneHeisenberg
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# The spin-1 Heisenberg gap in decimal form

The record `Leaderboard.Records.SpinOneHeisenberg.partial_spectra` gives, from the seed at 56
sites and `β₀ = 667/32`, the gap `Δ_L > log(22.864973) / (667/32)` for every even `L ≥ 56`. This
file bounds the logarithm: `Δ_L > 3/20` (`gapGT_three_twentieths`).
-/

open Real

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.SpinOneHeisenberg Leaderboard

/-- `3/20 ≤ log(22.864973) / (667/32)`: `exp(3.1265625) = e³ · (e^{81/10240})¹⁶` with
`e < 2.7182818286` and `e^y < 1/(1 - y)`. -/
theorem three_twentieths_le : (3 : ℝ) / 20 ≤ log 22864973e-6 / (667 / 32) := by
  rw [le_div_iff₀ (by norm_num), le_log_iff_exp_le (by norm_num)]
  have hx : (3 : ℝ) / 20 * (667 / 32) = ((3 : ℕ) : ℝ) * 1 + ((16 : ℕ) : ℝ) * (81 / 10240) := by
    norm_num
  rw [hx, exp_add, exp_nat_mul, exp_nat_mul]
  have h1 : exp 1 ≤ 2.7182818286 := exp_one_lt_d9.le
  have h2 : exp (81 / 10240) ≤ 10240 / 10159 := by
    have := (exp_bound_div_one_sub_of_interval' (x := (81 : ℝ) / 10240) (by norm_num)
      (by norm_num)).le
    norm_num at this ⊢
    exact this
  calc exp 1 ^ 3 * exp (81 / 10240) ^ 16
      ≤ (2.7182818286 : ℝ) ^ 3 * (10240 / 10159) ^ 16 :=
        mul_le_mul (pow_le_pow_left₀ (exp_pos _).le h1 _) (pow_le_pow_left₀ (exp_pos _).le h2 _)
          (by positivity) (by positivity)
    _ ≤ 22864973e-6 := by norm_num

/-- **The spin-1 Heisenberg gap, conditional on the seed at 56 sites.** If
`P_s(56, 667/32) ≥ 1 - 8.3823633·10⁻³` and `P_τ(112, 667/32) ≥ 1 - 1.6132177·10⁻²`, every even
ring of `L ≥ 56` sites has a nondegenerate ground state and gap `Δ_L > 3/20`. -/
theorem gapGT_three_twentieths
    (hseed : SeedBounds spectrum 56 (667 / 32) 83823633e-10 16132177e-9) {L : ℕ} (hL : 56 ≤ L)
    (hLe : Even L) : GapGT (spectrum L) (3 / 20) := by
  have h := Records.SpinOneHeisenberg.partial_spectra.2 hseed L hL hLe
  refine h.mono ?_
  have := three_twentieths_le
  push_cast
  convert this using 2

end CertifiedGroundStates.SpinOneHeisenberg
