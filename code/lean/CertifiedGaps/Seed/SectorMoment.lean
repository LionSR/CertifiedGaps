/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
import CertifiedGaps.Seed.CappedMass
import CertifiedGaps.Seed.Limits
import CertifiedGaps.Seed.Scheme

/-!
# Doubling even moments of a sector

The inverse row maps simultaneous trace approximations to approximations of one moment.
Its absolute row sum controls the error at both lengths, so a bound on the shorter
moment gives a bound on the longer one by squaring and taking a limit.
-/

noncomputable section

namespace CertifiedGaps

open Finset

/-- Recover one sector moment from a family of shifted traces at fixed temperature. -/
def sectorMoment (S : SectorScheme) (Z : Fin (S.t + 1) → ℕ → ℝ)
    (s : Fin (S.m + 1)) (n : ℕ) : ℝ :=
  ∑ g, (S.inv s g : ℝ) * Z g n

/-- A bound on an even sector moment squares at twice the length. This also applies
when only simultaneous finite approximations to the traces are available. -/
theorem sectorDouble {S : SectorScheme} (valid : S.Valid)
    {Z : Fin (S.t + 1) → ℕ → ℝ} {n : ℕ} (approx : SectorApprox S Z {n, n * 2})
    (s : Fin (S.m + 1)) (even : Even n) {u : ℝ} (hu : 0 ≤ u)
    (cap : sectorMoment S Z s n ≤ u) : sectorMoment S Z s (n * 2) ≤ u ^ 2 :=
  let w := fun g ↦ (S.inv s g : ℝ)
  let K := ∑ g, |w g|
  have hK : 0 ≤ K := sum_nonneg fun _ _ ↦ abs_nonneg _
  le_of_forall_small (K := 1 + K + 2 * u * K + K ^ 2) (by positivity) one_pos
    fun δ hδ hsmall ↦
    let ⟨ι, _, sec, x, hx⟩ := approx δ hδ
    have err (m : ℕ) (hm : m ∈ ({n, n * 2} : Finset ℕ)) :
        |(∑ i ∈ sec s, x i ^ m) - sectorMoment S Z s m| ≤ K * δ :=
      calc
        _ = |∑ g, w g * (S.trace sec x g m - Z g m)| := by
          simp only [w, mul_sub, sum_sub_distrib, S.sum_inv_mul_trace valid, sectorMoment]
        _ ≤ ∑ g, |w g * (S.trace sec x g m - Z g m)| := abs_sum_le_sum_abs _ _
        _ ≤ ∑ g, |w g| * δ := sum_le_sum fun g _ ↦
          (abs_mul _ _).trans_le (mul_le_mul_of_nonneg_left (hx m hm g) (abs_nonneg _))
        _ = K * δ := (sum_mul _ _ _).symm
    have mass : (∑ i ∈ sec s, x i ^ n) ≤ u + K * δ := by
      linarith only [cap, (abs_le.mp (err n (mem_insert_self ..))).2]
    have doubled : (∑ i ∈ sec s, x i ^ (n * 2)) ≤ (u + K * δ) ^ 2 :=
      have pos (i) (_ : i ∈ sec s) := even.pow_nonneg (x i)
      calc
        _ = ∑ i ∈ sec s, (x i ^ n) ^ 2 := sum_congr rfl fun _ _ ↦ pow_mul _ _ _
        _ ≤ (∑ i ∈ sec s, x i ^ n) ^ 2 :=
          sum_pow_le_pow_sum _ _ pos (by decide)
        _ ≤ _ := pow_le_pow_left₀ (sum_nonneg pos) mass 2
    have loss := (abs_le.mp (err (n * 2) (mem_insert_of_mem (mem_singleton_self _)))).1
    have small := mul_le_mul_of_nonneg_left hsmall.le (mul_nonneg (sq_nonneg K) hδ.le)
    by linarith only [loss, doubled, small, hδ]

end CertifiedGaps

end
