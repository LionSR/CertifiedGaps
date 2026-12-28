/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Collatz–Wielandt lower bound for a symmetric matrix with nonpositive off-diagonal entries

Let `H` be a real symmetric matrix with `H i j ≤ 0` for `i ≠ j` (a stoquastic Hamiltonian) and
let `v` be entrywise positive with `ℓ v ≤ H v` entrywise. Then `H ≥ ℓ`:
`ℓ ∑ xᵢ² ≤ ∑ᵢⱼ Hᵢⱼ xᵢ xⱼ` for every real `x` (`le_quadratic`), and for every complex `x`
(`le_quadratic_complex`).

One matrix–vector product with a positive vector therefore gives a lower bound on the ground
energy. The proof is the ground-state transformation: with `x = y v`,

  `∑ᵢⱼ Hᵢⱼ xᵢ xⱼ = ∑ᵢ yᵢ² vᵢ (H v)ᵢ - ½ ∑ᵢⱼ Hᵢⱼ vᵢ vⱼ (yᵢ - yⱼ)²`,

and both terms have a sign.
-/

open Finset

namespace CertifiedGroundStates.CollatzWielandt

variable {n : Type*} [Fintype n] {H : n → n → ℝ} {v : n → ℝ} {ℓ : ℝ}

/-- The ground-state transformation of a symmetric quadratic form. -/
theorem quadratic_eq (hH : ∀ i j, H i j = H j i) (v y : n → ℝ) :
    ∑ i, ∑ j, H i j * (y i * v i) * (y j * v j) =
      ∑ i, y i ^ 2 * v i * ∑ j, H i j * v j -
        (1 / 2) * ∑ i, ∑ j, H i j * v i * v j * (y i - y j) ^ 2 := by
  have e1 : ∀ i j, H i j * v i * v j * (y i - y j) ^ 2 =
      H i j * v i * v j * y i ^ 2 + H i j * v i * v j * y j ^ 2 -
        2 * (H i j * (y i * v i) * (y j * v j)) := fun i j ↦ by ring
  have hswap : ∑ i, ∑ j, H i j * v i * v j * y j ^ 2 = ∑ i, ∑ j, H i j * v i * v j * y i ^ 2 := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ ↦ sum_congr rfl fun j _ ↦ by rw [hH j i]; ring
  have hfirst : ∑ i, y i ^ 2 * v i * ∑ j, H i j * v j = ∑ i, ∑ j, H i j * v i * v j * y i ^ 2 :=
    sum_congr rfl fun i _ ↦ by
      rw [mul_sum]
      exact sum_congr rfl fun j _ ↦ by ring
  simp only [e1, sum_add_distrib, sum_sub_distrib, ← mul_sum]
  rw [hswap, hfirst]
  ring

/-- **Collatz–Wielandt lower bound**, real vectors. -/
theorem le_quadratic (hH : ∀ i j, H i j = H j i) (hoff : ∀ i j, i ≠ j → H i j ≤ 0)
    (hv : ∀ i, 0 < v i) (hℓ : ∀ i, ℓ * v i ≤ ∑ j, H i j * v j) (x : n → ℝ) :
    ℓ * ∑ i, x i ^ 2 ≤ ∑ i, ∑ j, H i j * x i * x j := by
  set y : n → ℝ := fun i ↦ x i / v i with hy
  have hx : ∀ i, x i = y i * v i := fun i ↦ by
    simp only [hy]; field_simp [(hv i).ne']
  have hq : ∑ i, ∑ j, H i j * x i * x j = ∑ i, ∑ j, H i j * (y i * v i) * (y j * v j) :=
    sum_congr rfl fun i _ ↦ sum_congr rfl fun j _ ↦ by rw [hx i, hx j]
  rw [hq, quadratic_eq hH v y]
  have h1 : ℓ * ∑ i, x i ^ 2 ≤ ∑ i, y i ^ 2 * v i * ∑ j, H i j * v j := by
    rw [mul_sum]
    refine sum_le_sum fun i _ ↦ ?_
    have := mul_le_mul_of_nonneg_left (hℓ i) (mul_nonneg (sq_nonneg (y i)) (hv i).le)
    calc ℓ * x i ^ 2 = y i ^ 2 * v i * (ℓ * v i) := by rw [hx i]; ring
      _ ≤ _ := this
  have h2 : ∑ i, ∑ j, H i j * v i * v j * (y i - y j) ^ 2 ≤ 0 :=
    sum_nonpos fun i _ ↦ sum_nonpos fun j _ ↦ by
      by_cases hij : i = j
      · subst hij; simp
      · exact mul_nonpos_of_nonpos_of_nonneg
          (mul_nonpos_of_nonpos_of_nonneg
            (mul_nonpos_of_nonpos_of_nonneg (hoff i j hij) (hv i).le) (hv j).le) (sq_nonneg _)
  linarith

/-- **Collatz–Wielandt lower bound**, complex vectors: the Hermitian form of a real symmetric
matrix is the sum of the forms of the real and imaginary parts. -/
theorem le_quadratic_complex (hH : ∀ i j, H i j = H j i) (hoff : ∀ i j, i ≠ j → H i j ≤ 0)
    (hv : ∀ i, 0 < v i) (hℓ : ∀ i, ℓ * v i ≤ ∑ j, H i j * v j) (x : n → ℂ) :
    ℓ * ∑ i, Complex.normSq (x i) ≤
      (∑ i, ∑ j, (H i j : ℂ) * (starRingEnd ℂ (x i)) * x j).re := by
  have hre := le_quadratic hH hoff hv hℓ fun i ↦ (x i).re
  have him := le_quadratic hH hoff hv hℓ fun i ↦ (x i).im
  have hsplit : (∑ i, ∑ j, (H i j : ℂ) * (starRingEnd ℂ (x i)) * x j).re =
      ∑ i, ∑ j, H i j * (x i).re * (x j).re + ∑ i, ∑ j, H i j * (x i).im * (x j).im := by
    rw [Complex.re_sum, ← sum_add_distrib]
    refine sum_congr rfl fun i _ ↦ ?_
    rw [Complex.re_sum, ← sum_add_distrib]
    refine sum_congr rfl fun j _ ↦ ?_
    simp only [Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
      Complex.conj_re, Complex.conj_im]
    ring
  have hns : ∑ i, Complex.normSq (x i) = ∑ i, (x i).re ^ 2 + ∑ i, (x i).im ^ 2 := by
    rw [← sum_add_distrib]
    exact sum_congr rfl fun i _ ↦ by rw [Complex.normSq_apply]; ring
  rw [hsplit, hns, mul_add]
  exact add_le_add hre him

end CertifiedGroundStates.CollatzWielandt
