/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Local.SpinTwoCartesian

/-!
# Magnetic and Cartesian bases for spin two

The rows of `U` follow increasing magnetic number. Its columns follow the Cartesian
quadrupoles of `G`. We check the intertwining equations before dividing by √2.
-/

@[expose] public section

open Matrix Real

noncomputable section

namespace CertifiedGaps.SpinTwo

def V : Matrix (Fin 5) (Fin 5) ℂ :=
  !![0, 0, Complex.I, 1, 0;
     Complex.I, 1, 0, 0, 0;
     0, 0, 0, 0, √2;
     Complex.I, -1, 0, 0, 0;
     0, 0, -Complex.I, 1, 0]

/-- Change from the real Cartesian basis to the magnetic basis. -/
def U : Matrix (Fin 5) (Fin 5) ℂ := (√2)⁻¹ • V

private theorem V_norm : Vᴴ * V = (2 : ℝ) • (1 : Matrix (Fin 5) (Fin 5) ℂ) :=
  Matrix.ext <| by
    norm_num [Fin.forall_fin_succ, V, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.one_apply,
      ← Complex.ofReal_mul]

/-- The basis change is unitary. -/
theorem U_unitary : Uᴴ * U = 1 := by
  rw [U, conjTranspose_smul, star_trivial, Matrix.smul_mul, Matrix.mul_smul, V_norm,
    smul_smul, ← mul_inv, Real.mul_self_sqrt (by norm_num), inv_smul_smul₀ (by norm_num)]

private theorem transport (A B : Matrix (Fin 5) (Fin 5) ℂ) (h : V * A = B * V) :
    U * A * Uᴴ = B :=
  have hu : U * A = B * U := by rw [U, Matrix.smul_mul, Matrix.mul_smul, h]
  calc
    _ = B * (U * Uᴴ) := by rw [hu, Matrix.mul_assoc]
    _ = B := by rw [mul_eq_one_comm.mp U_unitary, Matrix.mul_one]

private theorem sqrt_six : √6 = √2 * √3 := by
  rw [← Real.sqrt_mul (by norm_num), show (2 : ℝ) * 3 = 6 by norm_num]

private theorem sqrt_two_sq : ((√2 : ℝ) : ℂ) ^ 2 = 2 := by
  rw [← Complex.ofReal_pow, Real.sq_sqrt (by norm_num), Complex.ofReal_ofNat]

/-- The Cartesian x generator becomes i times the magnetic x spin. -/
theorem map_Gx : U * (G 0).map (↑) * Uᴴ = (Complex.I / 2) • (Splus + Sminus) :=
  transport _ _ <| Matrix.ext <| by
    norm_num [Fin.forall_fin_succ, V, G, Matrix.mul_apply, Fin.sum_univ_succ, Splus, Sminus,
      sqrt_six, map_ofNat]
    ring_nf
    norm_num [sqrt_two_sq, Complex.I_sq, ← mul_div_assoc]

/-- The Cartesian y generator becomes i times the magnetic y spin. -/
theorem map_Gy : U * (G 1).map (↑) * Uᴴ = (1 / 2 : ℂ) • (Splus - Sminus) :=
  transport _ _ <| Matrix.ext <| by
    norm_num [Fin.forall_fin_succ, V, G, Matrix.mul_apply, Fin.sum_univ_succ, Splus, Sminus,
      sqrt_six, map_ofNat]
    ring_nf
    norm_num [sqrt_two_sq, ← mul_div_assoc]

/-- The Cartesian z generator is diagonal in the magnetic basis. -/
theorem map_Gz : U * (G 2).map (↑) * Uᴴ = Complex.I • Sz :=
  transport _ _ <| Matrix.ext <| by
    norm_num [Fin.forall_fin_succ, V, G, Matrix.mul_apply, Fin.sum_univ_succ, Sz, diagonal_apply]
    ring_nf
    norm_num [Complex.I_sq]

end CertifiedGaps.SpinTwo

end
