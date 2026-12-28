/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOneSzFrame

/-!
# Spin correlation and string order as diagonal observables

In the `S^z` basis (label `i : Fin 3` has `S^z = i - 1`) the operators

* `S^z_a S^z_b` (`zzDiag`),
* `-S^z_a exp(iπ ∑_{a<k<b} S^z_k) S^z_b` (`stringDiag`, the string order parameter of den Nijs
  and Rommelse; `exp(iπ S^z)` is `-1` on `S^z = ±1` and `1` on `S^z = 0`)

are diagonal with entries of modulus at most one, so `Certified.diagonal_expectation` applies.
-/

namespace CertifiedGroundStates.SpinOneHeisenberg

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
open Matrix CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

/-- The matrix of `S^z_a S^z_b` in the `S^z` basis. -/
def zzOp (a b : Fin L) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  diagonal fun c ↦ (zzDiag a b c : ℂ)

/-- The matrix of the string operator in the `S^z` basis. -/
def stringOp (a b : Fin L) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  diagonal fun c ↦ (stringDiag a b c : ℂ)

/-- **String order and spin correlation in the true ground state.** From a certificate of
`szFrame L *ᵥ φ` with weight bound `w ≤ s²` and enclosures of the two expectation values in
`φ`: the same enclosures, widened by `2 s + 2 w`, hold in a lowest eigenvector of
`hamiltonianZ L`. -/
theorem Certified.string_order {φ : (Fin L → Fin 3) → ℂ} {lower upper w s : ℝ} {a b : Fin L}
    (h : Certified L (szFrame L *ᵥ φ) lower upper w) (hpos : 0 < nsq (szFrame L *ᵥ φ))
    (hs0 : 0 ≤ s) (hs : w ≤ s ^ 2) {slo shi zlo zhi : ℝ}
    (hslo : slo * nsq φ ≤ qform (stringOp a b) φ) (hshi : qform (stringOp a b) φ ≤ shi * nsq φ)
    (hzlo : zlo * nsq φ ≤ qform (zzOp a b) φ) (hzhi : qform (zzOp a b) φ ≤ zhi * nsq φ) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      slo - (2 * s + 2 * w) ≤ qform (stringOp a b) (groundZ L m₀) ∧
      qform (stringOp a b) (groundZ L m₀) ≤ shi + (2 * s + 2 * w) ∧
      zlo - (2 * s + 2 * w) ≤ qform (zzOp a b) (groundZ L m₀) ∧
      qform (zzOp a b) (groundZ L m₀) ≤ zhi + (2 * s + 2 * w) := by
  rw [nsq_mulVec_of_unitary (szFrame_conjTranspose_mul_self L)] at hpos
  obtain ⟨m₀, hmin, hd⟩ := h.diagonal_expectation hpos hs0 hs
  have h1 := hd (stringDiag a b) slo shi (abs_stringDiag_le a b) hslo hshi
  have h2 := hd (zzDiag a b) zlo zhi (abs_zzDiag_le a b) hzlo hzhi
  exact ⟨m₀, hmin, h1.1, h1.2, h2.1, h2.2⟩

end CertifiedGroundStates.SpinOneHeisenberg
