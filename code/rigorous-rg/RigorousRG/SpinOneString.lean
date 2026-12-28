/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import RigorousRG.SpinOneSzFrame

/-!
# Spin correlation and string order as diagonal observables

In the `S^z` basis (label `i : Fin 3` has `S^z = i - 1`) the operators

* `S^z_a S^z_b` (`zzDiag`),
* `-S^z_a exp(iπ ∑_{a<k<b} S^z_k) S^z_b` (`stringDiag`, the string order parameter of den Nijs
  and Rommelse; `exp(iπ S^z)` is `-1` on `S^z = ±1` and `1` on `S^z = 0`)

are diagonal with entries of modulus at most one, so `Certified.diagonal_expectation` applies.
-/

namespace RigorousRG.SpinOneHeisenberg

/-- `S^z` of the basis label. -/
def szValue (i : Fin 3) : ℝ := (i.val : ℝ) - 1

/-- `exp(iπ S^z)` of the basis label. -/
def parity (i : Fin 3) : ℝ := if i = 1 then 1 else -1

theorem abs_szValue_le (i : Fin 3) : |szValue i| ≤ 1 := by
  fin_cases i <;> norm_num [szValue]

theorem abs_parity (i : Fin 3) : |parity i| = 1 := by
  fin_cases i <;> simp [parity]

variable {L : ℕ}

/-- The diagonal of `S^z_a S^z_b`. -/
def zzDiag (a b : Fin L) (c : Fin L → Fin 3) : ℝ := szValue (c a) * szValue (c b)

/-- The diagonal of the string operator `-S^z_a exp(iπ ∑_{a<k<b} S^z_k) S^z_b`. -/
def stringDiag (a b : Fin L) (c : Fin L → Fin 3) : ℝ :=
  -(szValue (c a) * szValue (c b) * ∏ k ∈ Finset.Ioo a b, parity (c k))

theorem abs_zzDiag_le (a b : Fin L) (c : Fin L → Fin 3) : |zzDiag a b c| ≤ 1 := by
  rw [zzDiag, abs_mul]
  have h1 := abs_szValue_le (c a)
  have h2 := abs_szValue_le (c b)
  nlinarith [abs_nonneg (szValue (c a)), abs_nonneg (szValue (c b))]

theorem abs_stringDiag_le (a b : Fin L) (c : Fin L → Fin 3) : |stringDiag a b c| ≤ 1 := by
  rw [stringDiag, abs_neg, abs_mul, Finset.abs_prod, Finset.prod_congr rfl fun k _ ↦ abs_parity _,
    Finset.prod_const_one, mul_one]
  exact abs_zzDiag_le a b c

end RigorousRG.SpinOneHeisenberg
