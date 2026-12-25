/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Local.SpinTwoRotation
public import CertifiedGaps.Local.SpinOne
public import CertifiedGaps.Ring.Conjugation
public import CertifiedGaps.Transfer.SingleSiteLimit

/-!
# Spin-two exchange in the two bases

The single-site transfer construction uses real generators. The numerical traces
use the magnetic basis. Only the closing bond changes under the z twist.
-/

@[expose] public section

open Matrix
open scoped Kronecker

namespace CertifiedGaps.SpinTwoHeisenberg

open SpinTwo SingleSite

private theorem turn_raise : halfTurnᴴ * Splus * halfTurn = -Splus := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [halfTurn, Splus, diagonal_conjTranspose]

private theorem turn_z : halfTurnᴴ * Sz * halfTurn = Sz := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [halfTurn, Sz, diagonal_conjTranspose]

private theorem signed_exchange (r : Fin 3 → ℝ) (hr : r 1 = r 0) (hz' : r 2 = 1) :
    (U ⊗ₖ U) * signedBond G r * (U ⊗ₖ U)ᴴ =
      Sz ⊗ₖ Sz + (r 0 / 2) • (Splus ⊗ₖ Sminus + Sminus ⊗ₖ Splus) := by
  simp only [signedBond, bondC, Fin.sum_univ_three, Matrix.mul_neg, Matrix.neg_mul,
    Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, kronecker_conj,
    map_Gx, map_Gy, map_Gz, hr, hz']
  ext ⟨i, j⟩ ⟨k, l⟩
  simp only [Matrix.neg_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply,
    kroneckerMap_apply, smul_eq_mul, Complex.real_smul, Complex.ofReal_div, Complex.ofReal_one,
    Complex.ofReal_ofNat]
  ring_nf
  rw [Complex.I_sq]
  ring

private theorem turn_lower : halfTurnᴴ * Sminus * halfTurn = -Sminus := by
  simpa only [Sminus, conjTranspose_mul, conjTranspose_neg, conjTranspose_conjTranspose,
    Matrix.mul_assoc] using congrArg Matrix.conjTranspose turn_raise

private theorem twist_eq : twistedBondZ =
    Sz ⊗ₖ Sz + (-1 / 2 : ℝ) • (Splus ⊗ₖ Sminus + Sminus ⊗ₖ Splus) := by
  simp only [twistedBondZ, exchange, conjTranspose_kronecker, conjTranspose_one, Matrix.mul_add,
    Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, ← mul_kronecker_mul, Matrix.one_mul,
    Matrix.mul_one, turn_z, turn_raise, turn_lower]
  ext ⟨i, j⟩ ⟨k, l⟩
  simp [Matrix.smul_apply, Complex.real_smul]
  ring

/-- The basis used for the real transfer leaves both Gibbs traces unchanged. -/
theorem signedBond_conj (r : Fin 3 → ℝ) (hr : r 1 = r 0) (hz : r 2 = 1) :
    (Uᴴ ⊗ₖ Uᴴ)ᴴ * signedBond G r * (Uᴴ ⊗ₖ Uᴴ) =
      Sz ⊗ₖ Sz + (r 0 / 2) • (Splus ⊗ₖ Sminus + Sminus ⊗ₖ Splus) := by
  simpa only [conjTranspose_kronecker, conjTranspose_conjTranspose] using signed_exchange r hr hz

/-- The real transfer bond gives the periodic magnetic exchange. -/
theorem conj_exchange :
    (Uᴴ ⊗ₖ Uᴴ)ᴴ * signedBond G (fun _ ↦ 1) * (Uᴴ ⊗ₖ Uᴴ) = exchange :=
  signedBond_conj _ rfl rfl

/-- The sign twist in the transfer construction gives the magnetic half turn. -/
theorem conj_twistedExchange :
    (Uᴴ ⊗ₖ Uᴴ)ᴴ * signedBond G SpinOne.rotZ * (Uᴴ ⊗ₖ Uᴴ) = twistedBondZ :=
  (signedBond_conj SpinOne.rotZ rfl rfl).trans twist_eq.symm

end CertifiedGaps.SpinTwoHeisenberg
