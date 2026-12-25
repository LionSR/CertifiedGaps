/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Seed.Reseed

/-!
# Doubling even moments of a sector

The inverse row maps simultaneous trace approximations to approximations of one moment.
Its absolute row sum controls the error at both lengths, so a bound on the shorter
moment gives a bound on the longer one by squaring and taking a limit.
-/

@[expose] public section

noncomputable section

namespace CertifiedGaps

open Finset

/-- Recover one sector moment from a family of shifted traces at fixed temperature. -/
def sectorMoment (S : SectorScheme) (Z : Fin (S.t + 1) → ℕ → ℝ)
    (s : Fin (S.m + 1)) (n : ℕ) : ℝ :=
  ∑ g, (S.inv s g : ℝ) * Z g n

/-- Apply a row of the inverse to obtain the power sums used for spin-one reseeding. -/
theorem SectorApprox.moment {S : SectorScheme} {Z : Fin (S.t + 1) → ℕ → ℝ}
    {ns : Finset ℕ} (approx : SectorApprox S Z ns) (valid : S.Valid)
    (s : Fin (S.m + 1)) : PowerSumApprox (sectorMoment S Z s) ns :=
  let w := fun g ↦ (S.inv s g : ℝ)
  let K := ∑ g, |w g|
  have hK : 0 ≤ K := sum_nonneg fun _ _ ↦ abs_nonneg _
  fun δ hδ ↦
    let ε := δ / (1 + K)
    have hε : 0 < ε := div_pos hδ (by positivity)
    let ⟨ι, _, sec, x, hx⟩ := approx ε hε
    ⟨↥(sec s), inferInstance, fun i ↦ x i, fun m hm ↦
      calc
        _ = |∑ i ∈ sec s, x i ^ m - sectorMoment S Z s m| := by
          rw [← Finset.sum_attach (sec s) (fun i ↦ x i ^ m)]
          rfl
        _ = |∑ g, w g * (S.trace sec x g m - Z g m)| := by
          simp only [w, mul_sub, sum_sub_distrib, S.sum_inv_mul_trace valid, sectorMoment]
        _ ≤ ∑ g, |w g| * ε := (abs_sum_le_sum_abs _ _).trans <| sum_le_sum fun g _ ↦
          (abs_mul _ _).trans_le (mul_le_mul_of_nonneg_left (hx m hm g) (abs_nonneg _))
        _ = K * ε := (sum_mul _ _ _).symm
        _ ≤ (1 + K) * ε := mul_le_mul_of_nonneg_right (by linarith) hε.le
        _ = δ := mul_div_cancel₀ _ (by positivity)⟩

/-- An upper bound on an even moment squares at twice the length. -/
theorem PowerSumApprox.double {Z : ℕ → ℝ} {n : ℕ} (approx : PowerSumApprox Z {n, n * 2})
    (even : Even n) {u : ℝ} (hu : 0 ≤ u) (cap : Z n ≤ u) : Z (n * 2) ≤ u ^ 2 :=
  le_of_forall_small (K := 2 + 2 * u) (by positivity) one_pos fun δ hδ hsmall ↦
    let ⟨ι, _, x, hx⟩ := approx δ hδ
    have mass : (∑ i, x i ^ n) ≤ u + δ := by
      linarith only [cap, (abs_le.mp (hx n (mem_insert_self ..))).2]
    have doubled : (∑ i, x i ^ (n * 2)) ≤ (u + δ) ^ 2 :=
      have pos (i) (_ : i ∈ @univ ι _) := even.pow_nonneg (x i)
      calc
        _ = ∑ i, (x i ^ n) ^ 2 := sum_congr rfl fun _ _ ↦ pow_mul _ _ _
        _ ≤ (∑ i, x i ^ n) ^ 2 := sum_pow_le_pow_sum _ _ pos (by decide)
        _ ≤ _ := pow_le_pow_left₀ (sum_nonneg pos) mass 2
    have loss := (abs_le.mp (hx (n * 2) (mem_insert_of_mem (mem_singleton_self _)))).1
    by linarith only [loss, doubled, mul_le_mul_of_nonneg_right hsmall.le hδ.le]

end CertifiedGaps

end
