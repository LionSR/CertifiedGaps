/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureInterp
import Leaderboard.PressureSpinOneData
import Leaderboard.RPRing
import CertifiedGaps.Heisenberg.Main

/-!
# The spin-1 Heisenberg chain from the finite pressure comparison

Not a record: `gap_of_inputs` is conditional on `Pressure.Inputs`, which is certified by
`code/models/spin1_all_lengths` (interval arithmetic and proofs on paper) and not proved in Lean.

The kernel accepts the certificate `data` on the grid of 81 lengths (40 to 16402 sites) and 65
inverse temperatures (29/2 to 1800) (`Leaderboard.PressureSpinOneData`). With the proved moment
inequalities of the spin-1 ring, `seedBounds_of_inputs` gives the seeds
`P_s(8200, 1685) ≥ 1 - 10⁻²⁵⁷` and `P_τ(16400, 1685) ≥ 1 - 2 · 10⁻²⁵⁷` from the hypotheses
`Inputs spectrum data true σ`:

* the ground energy of the ring of 16402 sites is at most `-16402 σ`;
* `e^{-σ n t₀} Z_n(t₀) ≤ 1 + A(n, t₀)` at `t₀ = 29/2` for the 81 lengths;
* at each length, three levels below every level other than the lowest, and six further levels
  for each trial energy of the certificate (lengths 60 to 224);
* the capped power-sum inequality with multiplicity 3 in the spatial direction.

`seeded` is the chain from these seeds: six doublings, `log r / 1685 > 0.350209`.
-/

namespace Leaderboard.Pressure.SpinOne

open CertifiedGaps CertifiedGaps.SpinOneHeisenberg

/-- The chain from the seed `(n₀, β₀) = (8200, 1685)` with defects `10⁻²⁵⁷` and `2 · 10⁻²⁵⁷`:
`log r / β₀ ≥ 0.350209`. -/
def chain : ChainCertificate where
  s := [1e-257, 80000001e-521, 28800001e-1033, 24780803e-2058, 13959487e-4108, 39575317e-8209,
      31331416e-16410]
  t := [2e-257, 80000001e-521, 12800001e-1033, 32768006e-2059, 21474845e-4110, 92233794e-8213,
      17014146e-16417]
  r := 18975966e249
  ε := 31331416e-16410

theorem chain_valid : chain.Valid := by decide +kernel

/-- The gap of the spin-1 Heisenberg chain from the seeds at 8200 sites and `β₀ = 1685`. -/
theorem seeded : Record.Seeded spectrum 8200 18975966e249 1685 8200 1e-257 2e-257 :=
  Record.Seeded.of_chain spectrum (fun β hβ ↦ by
    rw [partitionFunction_spectrum]
    exact (spatialMomentBounds β hβ).mono (by norm_num)) _ chain_valid

/-- The moment inequalities above the first length of the grid. -/
theorem momentBounds : HasSpatialMomentBounds spectrum (data.n 0) := fun β hβ ↦
  (hasSpatialMomentBounds β hβ).mono two_le

/-- **The seeds from the finite inputs.** -/
theorem seedBounds {σ : ℝ} (hI : Inputs spectrum data true σ) :
    SeedBounds spectrum 8200 1685 1e-257 2e-257 :=
  seedBounds_of_inputs consts_ok frame_ok grid_ok rows_ok seed_ok momentBounds hI
    (by norm_num) (by decide +kernel) (by decide +kernel)

/-- **The gap from the finite inputs.** For every even `L ≥ 8200` the spin-1 Heisenberg ring has
a nondegenerate lowest level and `Δ_L > log(1.8975966 · 10²⁵⁶) / 1685 > 0.350209`. -/
theorem gap_of_inputs {σ : ℝ} (hI : Inputs spectrum data true σ) :
    UniformGap spectrum 8200 18975966e249 1685 :=
  seeded.2 (seedBounds hI)

/-- A lower bound on `log r / β₀` from a check `rateOk`. -/
theorem rate_ge_of {p q k : ℕ} {c : ℝ} (h : rateOk p q k chainRate = true)
    (e : c * 1685 = (k : ℝ) * ((p : ℝ) / q)) :
    c ≤ Real.log ((18975966e249 : ℚ) : ℝ) / ((1685 : ℚ) : ℝ) := by
  have h := exp_le_of_rateOk h
  have hr : ((18975966e249 : ℚ) : ℝ) = (chainRate : ℝ) := by
    have e1 : (18975966e249 : ℚ) = 18975966 * 10 ^ 249 := by norm_num
    rw [e1]
    unfold chainRate
    rw [Nat.cast_mul, p10_cast, Rat.cast_mul, Rat.cast_pow]
    norm_num
  have hpos : (0 : ℝ) < chainRate := (Real.exp_pos _).trans_le h
  have e' : c * ((1685 : ℚ) : ℝ) = (k : ℝ) * ((p : ℝ) / q) := by
    rw [← e]
    norm_num
  rw [hr, le_div_iff₀ (by norm_num), Real.le_log_iff_exp_le hpos, e']
  exact h

/-- The bound of the chain is at least `7/20`. -/
theorem rate_ge : (7 : ℝ) / 20 ≤ Real.log ((18975966e249 : ℚ) : ℝ) / ((1685 : ℚ) : ℝ) :=
  rate_ge_of rate_ok (by norm_num)

/-- The kernel check of `e^{1685 · 0.350209} ≤ r`, as `64 · 118020433 / 12800000`. -/
theorem rate_ok_chain : rateOk 118020433 12800000 64 chainRate = true := by decide +kernel

/-- The bound of the chain is at least `0.350209`. -/
theorem chain_rate_ge :
    (350209 : ℝ) / 1000000 ≤ Real.log ((18975966e249 : ℚ) : ℝ) / ((1685 : ℚ) : ℝ) :=
  rate_ge_of rate_ok_chain (by norm_num)

/-- **The decimal form of `gap_of_inputs`.** For every even `L ≥ 8200` the spin-1 Heisenberg
ring has a nondegenerate lowest level and `Δ_L > 0.350209`. -/
theorem gap_gt_of_inputs {σ : ℝ} (hI : Inputs spectrum data true σ) (L : ℕ) (hLe : Even L)
    (hL : 8200 ≤ L) : GapGT (spectrum L) (350209 / 1000000) := by
  obtain ⟨m₀, hm⟩ := gap_of_inputs hI L hL hLe
  exact ⟨m₀, fun m hne ↦ by linarith [hm m hne, chain_rate_ge]⟩

/-- **Every even length from 40 sites.** With the finite inputs, and three levels below every
level other than the lowest on the even rings of 40 to 8200 sites, the spin-1 Heisenberg ring
of every even length `L ≥ 40` has a nondegenerate lowest level and `Δ_L > 7/20`. -/
theorem gap_even_of_inputs {σ : ℝ} (hI : Inputs spectrum data true σ)
    (hT : ∀ L, Even L → 40 ≤ L → L ≤ 8200 → TripletFirst (spectrum L)) (L : ℕ) (hLe : Even L)
    (hL : 40 ≤ L) : GapGT (spectrum L) (7 / 20) := by
  by_cases h : L ≤ 8200
  · have key := gap_below (cn := 7) (cd := 20) consts_ok frame_ok grid_ok rows_ok momentBounds hI
      interp_ok (by norm_num) (by rw [length_ns]; norm_num) hLe (by rw [n_zero]; exact hL)
      (by rw [n_seed]; exact h) (hT L hLe hL h)
    have e : ((7 : ℕ) : ℝ) / ((20 : ℕ) : ℝ) = 7 / 20 := by norm_num
    rw [e] at key
    exact key
  · obtain ⟨m₀, hm⟩ := gap_of_inputs hI L (by omega) hLe
    exact ⟨m₀, fun m hne ↦ by linarith [hm m hne, rate_ge]⟩

end Leaderboard.Pressure.SpinOne
