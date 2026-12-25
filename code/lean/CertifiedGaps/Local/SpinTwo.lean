/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.Matrix.Spectrum
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.LinearAlgebra.Matrix.Kronecker

/-!
# Spin-two exchange in the magnetic basis

The basis is ordered by magnetic number from `-2` through `2`. Raising and lowering
operators express the unit-coupling exchange without introducing imaginary entries.
-/

@[expose] public section

open Matrix
open scoped Kronecker

noncomputable section

namespace CertifiedGaps.SpinTwo

/-- Spin along the quantization axis, in units with ℏ = 1. -/
def Sz : Matrix (Fin 5) (Fin 5) ℂ :=
  diagonal fun i ↦ (((i.val : ℝ) - 2 : ℝ) : ℂ)

/-- The raising matrix. Its four nonzero entries are `√(6 - m(m+1))`. -/
def Splus : Matrix (Fin 5) (Fin 5) ℂ :=
  !![0, 0, 0, 0, 0;
     2, 0, 0, 0, 0;
     0, Real.sqrt 6, 0, 0, 0;
     0, 0, Real.sqrt 6, 0, 0;
     0, 0, 0, 2, 0]

/-- The lowering matrix is the adjoint of the raising matrix. -/
def Sminus : Matrix (Fin 5) (Fin 5) ℂ := Splusᴴ

/-- The rotation by π about the z axis acts by the magnetic parity `(-1)^m`. -/
def halfTurn : Matrix (Fin 5) (Fin 5) ℂ := diagonal ![1, -1, 1, -1, 1]

/-- The unit-coupling antiferromagnetic exchange on one bond. -/
def exchange : Matrix (Fin 5 × Fin 5) (Fin 5 × Fin 5) ℂ :=
  Sz ⊗ₖ Sz + (1 / 2 : ℝ) • (Splus ⊗ₖ Sminus + Sminus ⊗ₖ Splus)

/-- The z twist conjugates the second endpoint, site zero of the closing bond. -/
def twistedBondZ : Matrix (Fin 5 × Fin 5) (Fin 5 × Fin 5) ℂ :=
  let U := (1 : Matrix (Fin 5) (Fin 5) ℂ) ⊗ₖ halfTurn
  Uᴴ * exchange * U

/-- The magnetic observable is Hermitian. -/
theorem Sz_isHermitian : Sz.IsHermitian :=
  isHermitian_diagonal_iff.mpr fun i ↦ by simp [IsSelfAdjoint]

/-- Raising and lowering are exchanged by adjoint, leaving the exchange invariant. -/
theorem exchange_isHermitian : exchange.IsHermitian := by
  simp only [IsHermitian, exchange, Sminus, conjTranspose_add, conjTranspose_smul,
    conjTranspose_kronecker, conjTranspose_conjTranspose, Sz_isHermitian.eq, star_trivial, add_comm]

/-- Conjugating the closing bond preserves Hermiticity. -/
theorem twistedBondZ_isHermitian : twistedBondZ.IsHermitian :=
  isHermitian_conjTranspose_mul_mul _ exchange_isHermitian

end CertifiedGaps.SpinTwo

end
