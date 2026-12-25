/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import Mathlib.Analysis.Matrix.Spectrum
public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-!
# Quadratic forms, eigenbases and eigenvalue counts

Shared vocabulary for the eigenvalue-counting layer (`CertifiedGaps.Spectral.*`). Everything is
stated for matrices over a field `𝕜` with `[RCLike 𝕜]`, so it applies verbatim to real symmetric
(`𝕜 = ℝ`) and complex Hermitian (`𝕜 = ℂ`) matrices on a finite index type.

* `qform A x = Re ⟪x, A x⟫` and `nsq x = ‖x‖² = Re ⟪x, x⟫`, both real and computed with the
  plain dot product of `n → 𝕜` (no `EuclideanSpace` coercions), with their algebra: linearity of
  the form in the matrix (`qform_add_left`, `qform_sum`, `qform_smul_one_sub`, ...), compression
  `qform_mulVec` and conjugation `qform_conj`, and `nsq_smul`;
* squared norms of real and integer vectors (`nsq_real`, `nsq_ofReal`, `nsq_intCast`);
* unitaries preserve squared norms (`nsq_mulVec_of_unitary`, `nsq_conjTranspose_mulVec`), and the
  squared column norms of a matrix add up to its squared Frobenius norm
  (`sum_nsq_mulVec_single`);
* `eigU hA`: the unitary of eigenvectors, with `qform_eigU`: in the eigenbasis the form is
  `∑ λᵢ ‖yᵢ‖²`, and `mulVec_eigU_single`: its columns are eigenvectors;
* `countBelow s a t = #{i ∈ s : a i < t}` and `eigCount hA t = #{i : λᵢ < t}`, the eigenvalue
  counting function. Sorted-eigenvalue statements (Weyl monotonicity, Courant–Fischer) are
  phrased through counting functions, which avoids choosing a sorting of `hA.eigenvalues`.
-/

@[expose] public section

open Matrix

namespace CertifiedGaps.Spectral

variable {𝕜 : Type*} [RCLike 𝕜] {n : Type*} [Fintype n]

/-! ### Quadratic form and squared norm -/

/-- The real quadratic form `Re ⟪x, A x⟫` of a square matrix. -/
noncomputable def qform (A : Matrix n n 𝕜) (x : n → 𝕜) : ℝ := RCLike.re (star x ⬝ᵥ (A *ᵥ x))

/-- The squared Euclidean norm `Re ⟪x, x⟫ = ∑ᵢ ‖xᵢ‖²` of a vector. -/
noncomputable def nsq (x : n → 𝕜) : ℝ := RCLike.re (star x ⬝ᵥ x)

theorem nsq_eq_sum (x : n → 𝕜) : nsq x = ∑ i, ‖x i‖ ^ 2 := by
  simp only [nsq, dotProduct, Pi.star_apply, map_sum]
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [RCLike.star_def, RCLike.conj_mul, ← RCLike.ofReal_pow, RCLike.ofReal_re]

theorem nsq_nonneg (x : n → 𝕜) : 0 ≤ nsq x := by
  rw [nsq_eq_sum]; positivity

theorem nsq_eq_zero_iff {x : n → 𝕜} : nsq x = 0 ↔ x = 0 := by
  rw [nsq_eq_sum, Finset.sum_eq_zero_iff_of_nonneg (fun i _ ↦ by positivity)]
  simp [funext_iff]

theorem nsq_pos {x : n → 𝕜} (hx : x ≠ 0) : 0 < nsq x :=
  (nsq_nonneg x).lt_of_ne (Ne.symm (mt nsq_eq_zero_iff.1 hx))

@[simp] theorem nsq_zero : nsq (0 : n → 𝕜) = 0 := nsq_eq_zero_iff.2 rfl

/-- `‖u • x‖² = |u|² ‖x‖²`. -/
theorem nsq_smul (u : 𝕜) (x : n → 𝕜) : nsq (u • x) = ‖u‖ ^ 2 * nsq x := by
  simp only [nsq_eq_sum, Pi.smul_apply, smul_eq_mul, norm_mul, mul_pow, Finset.mul_sum]

/-- On real vectors, `nsq` is the plain sum of squares. -/
theorem nsq_real (v : n → ℝ) : nsq v = ∑ i, v i ^ 2 := by
  simp [nsq_eq_sum, sq_abs]

/-- A real vector viewed in `𝕜ⁿ` has the same squared norm. -/
theorem nsq_ofReal (v : n → ℝ) : nsq (fun i ↦ (v i : 𝕜)) = ∑ i, v i ^ 2 := by
  simp [nsq_eq_sum, sq_abs]

/-- The squared norm of an integer vector, viewed in `𝕜ⁿ`, is the integer `∑ᵢ xᵢ²`. -/
theorem nsq_intCast (x : n → ℤ) : nsq (fun i ↦ (x i : 𝕜)) = ((∑ i, x i ^ 2 : ℤ) : ℝ) := by
  have h := nsq_ofReal (𝕜 := 𝕜) fun i ↦ (x i : ℝ)
  simp only [RCLike.ofReal_intCast] at h
  rw [h]
  push_cast
  rfl

theorem qform_one [DecidableEq n] (x : n → 𝕜) : qform (1 : Matrix n n 𝕜) x = nsq x := by
  simp [qform, nsq]

theorem qform_add_left (A B : Matrix n n 𝕜) (x : n → 𝕜) :
    qform (A + B) x = qform A x + qform B x := by
  simp [qform, add_mulVec, dotProduct_add]

/-- The quadratic form is additive in the matrix. -/
theorem qform_sum {ι : Type*} (s : Finset ι) (A : ι → Matrix n n 𝕜) (x : n → 𝕜) :
    qform (∑ i ∈ s, A i) x = ∑ i ∈ s, qform (A i) x := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [qform]
  | insert i s hi ih => rw [Finset.sum_insert hi, Finset.sum_insert hi, qform_add_left, ih]

theorem qform_sub_left (A B : Matrix n n 𝕜) (x : n → 𝕜) :
    qform (A - B) x = qform A x - qform B x := by
  simp [qform, sub_mulVec, dotProduct_sub]

/-- The quadratic form of `-A` is minus that of `A`. -/
theorem qform_neg_left (A : Matrix n n 𝕜) (x : n → 𝕜) : qform (-A) x = -qform A x := by
  simp [qform, neg_mulVec]

theorem qform_smul_left (r : ℝ) (A : Matrix n n 𝕜) (x : n → 𝕜) :
    qform ((r : 𝕜) • A) x = r * qform A x := by
  simp [qform, smul_mulVec, dotProduct_smul, RCLike.smul_re]

/-- The form of `A - t • 1` is the form of `A` shifted by `t ‖x‖²`. -/
theorem qform_sub_smul_one [DecidableEq n] (A : Matrix n n 𝕜) (t : ℝ) (x : n → 𝕜) :
    qform (A - (t : 𝕜) • 1) x = qform A x - t * nsq x := by
  rw [qform_sub_left, qform_smul_left, qform_one]

/-- The form of `t - A` is `t ‖x‖²` minus the form of `A`. -/
theorem qform_smul_one_sub [DecidableEq n] (t : ℝ) (A : Matrix n n 𝕜) (x : n → 𝕜) :
    qform ((t : 𝕜) • 1 - A) x = t * nsq x - qform A x := by
  rw [qform_sub_left, qform_smul_left, qform_one]

theorem qform_zero_right (A : Matrix n n 𝕜) : qform A 0 = 0 := by simp [qform]

/-- `⟪M y, M z⟫ = ⟪y, Mᴴ M z⟫`. -/
theorem star_mulVec_dotProduct_mulVec {m : Type*} [Fintype m] (M : Matrix n m 𝕜)
    (y z : m → 𝕜) : star (M *ᵥ y) ⬝ᵥ (M *ᵥ z) = star y ⬝ᵥ ((Mᴴ * M) *ᵥ z) := by
  rw [star_mulVec, ← dotProduct_mulVec, mulVec_mulVec]

/-- Compression: the form of `A` at `M y` is the form of `Mᴴ A M` at `y`. -/
theorem qform_mulVec {m : Type*} [Fintype m] (A : Matrix n n 𝕜) (M : Matrix n m 𝕜)
    (y : m → 𝕜) : qform A (M *ᵥ y) = qform (Mᴴ * A * M) y := by
  simp only [qform]
  rw [star_mulVec, ← dotProduct_mulVec, mulVec_mulVec, mulVec_mulVec, Matrix.mul_assoc]

/-- The form of a conjugate `M A Mᴴ` at `x` is the form of `A` at `Mᴴ x`. -/
theorem qform_conj (M A : Matrix n n 𝕜) (x : n → 𝕜) :
    qform (M * A * Mᴴ) x = qform A (Mᴴ *ᵥ x) := by
  rw [qform_mulVec, conjTranspose_conjTranspose]

/-- The squared norm of `M y` is the form of the Gram matrix `Mᴴ M` at `y`. -/
theorem nsq_mulVec {m : Type*} [Fintype m] (M : Matrix n m 𝕜) (y : m → 𝕜) :
    nsq (M *ᵥ y) = qform (Mᴴ * M) y := by
  simp only [nsq, qform, star_mulVec_dotProduct_mulVec]

/-- For a Hermitian matrix the cross term of the form is symmetric. -/
theorem qform_add (A : Matrix n n 𝕜) (hA : A.IsHermitian) (x y : n → 𝕜) :
    qform A (x + y) = qform A x + 2 * RCLike.re (star y ⬝ᵥ (A *ᵥ x)) + qform A y := by
  have hsym : RCLike.re (star x ⬝ᵥ (A *ᵥ y)) = RCLike.re (star y ⬝ᵥ (A *ᵥ x)) := by
    rw [star_dotProduct, star_mulVec, hA.eq, ← dotProduct_mulVec, RCLike.star_def,
      RCLike.conj_re]
  simp only [qform, mulVec_add, dotProduct_add, add_dotProduct, star_add, map_add]
  rw [hsym]; ring

/-! ### Unitaries and columns -/

/-- A unitary matrix preserves squared norms. -/
theorem nsq_mulVec_of_unitary [DecidableEq n] {U : Matrix n n 𝕜} (hU : Uᴴ * U = 1)
    (v : n → 𝕜) : nsq (U *ᵥ v) = nsq v := by
  rw [nsq_mulVec, hU, qform_one]

/-- A co-isometry `M Mᴴ = 1` makes `Mᴴ` an isometry. -/
theorem nsq_conjTranspose_mulVec [DecidableEq n] {M : Matrix n n 𝕜} (hM : M * Mᴴ = 1)
    (x : n → 𝕜) : nsq (Mᴴ *ᵥ x) = nsq x :=
  nsq_mulVec_of_unitary (by rwa [conjTranspose_conjTranspose]) x

/-- The sum of the squared column norms is the squared Frobenius norm `Re Tr (Mᴴ M)`. -/
theorem sum_nsq_mulVec_single {m : Type*} [Fintype m] [DecidableEq n] (M : Matrix m n 𝕜) :
    ∑ r, nsq (M *ᵥ Pi.single r 1) = RCLike.re (trace (Mᴴ * M)) := by
  simp only [nsq_eq_sum, mulVec_single_one, col_apply, trace, diag_apply, Matrix.mul_apply,
    conjTranspose_apply, map_sum]
  refine Finset.sum_congr rfl fun r _ ↦ Finset.sum_congr rfl fun i _ ↦ ?_
  rw [RCLike.star_def, RCLike.conj_mul, ← RCLike.ofReal_pow, RCLike.ofReal_re]

/-! ### The eigenbasis -/

variable [DecidableEq n] {A : Matrix n n 𝕜} (hA : A.IsHermitian)

/-- The unitary matrix whose columns are the eigenvectors `hA.eigenvectorBasis`. -/
noncomputable abbrev eigU : Matrix n n 𝕜 := (hA.eigenvectorUnitary : Matrix n n 𝕜)

theorem eigU_star_mul : (eigU hA)ᴴ * eigU hA = 1 := Unitary.coe_star_mul_self _

theorem eigU_mul_star : eigU hA * (eigU hA)ᴴ = 1 := Unitary.coe_mul_star_self _

/-- `Uᴴ A U` is the diagonal matrix of eigenvalues. -/
theorem eigU_conj :
    (eigU hA)ᴴ * A * eigU hA = diagonal (fun i ↦ (hA.eigenvalues i : 𝕜)) := by
  have hspec : A = eigU hA * diagonal (fun i ↦ (hA.eigenvalues i : 𝕜)) * (eigU hA)ᴴ := by
    conv_lhs => rw [hA.spectral_theorem, Unitary.conjStarAlgAut_apply]
    rfl
  generalize hU : eigU hA = U at hspec
  have h1 : Uᴴ * U = 1 := hU ▸ eigU_star_mul hA
  conv_lhs => rw [hspec]
  simp only [Matrix.mul_assoc]
  rw [h1, Matrix.mul_one, ← Matrix.mul_assoc, h1, Matrix.one_mul]

/-- A unitary preserves the squared norm. -/
theorem nsq_eigU (y : n → 𝕜) : nsq (eigU hA *ᵥ y) = nsq y :=
  nsq_mulVec_of_unitary (eigU_star_mul hA) y

/-- In the eigenbasis the quadratic form is `∑ λᵢ ‖yᵢ‖²`. -/
theorem qform_eigU (y : n → 𝕜) :
    qform A (eigU hA *ᵥ y) = ∑ i, hA.eigenvalues i * ‖y i‖ ^ 2 := by
  rw [qform_mulVec, eigU_conj]
  simp only [qform, mulVec_diagonal, dotProduct, Pi.star_apply, map_sum]
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [mul_left_comm, RCLike.star_def, RCLike.conj_mul, ← RCLike.ofReal_pow,
    ← RCLike.ofReal_mul, RCLike.ofReal_re]

/-- Every vector is `U y` for `y = Uᴴ x`. -/
theorem eigU_mulVec_star (x : n → 𝕜) : eigU hA *ᵥ ((eigU hA)ᴴ *ᵥ x) = x := by
  rw [mulVec_mulVec, eigU_mul_star, one_mulVec]

/-- The `i`-th column of the eigenvector unitary is an eigenvector with eigenvalue `λᵢ`. -/
theorem mulVec_eigU_single (i : n) :
    A *ᵥ (eigU hA *ᵥ Pi.single i 1) = (hA.eigenvalues i : 𝕜) • (eigU hA *ᵥ Pi.single i 1) := by
  have hAU : A * eigU hA = eigU hA * diagonal (fun i ↦ (hA.eigenvalues i : 𝕜)) := by
    rw [← eigU_conj hA, ← Matrix.mul_assoc, ← Matrix.mul_assoc, eigU_mul_star, Matrix.one_mul]
  have hD : diagonal (fun i ↦ (hA.eigenvalues i : 𝕜)) *ᵥ Pi.single i 1 =
      (hA.eigenvalues i : 𝕜) • Pi.single i 1 := by
    ext k
    rw [mulVec_diagonal, Pi.smul_apply, smul_eq_mul]
    by_cases hk : k = i
    · subst hk; simp
    · simp [hk]
  rw [mulVec_mulVec, hAU, ← mulVec_mulVec, hD, mulVec_smul]

/-! ### Counting functions -/

/-- The number `#{i ∈ s : a i < t}` of values strictly below `t`. -/
noncomputable def countBelow {ι : Type*} (s : Finset ι) (a : ι → ℝ) (t : ℝ) : ℕ :=
  (s.filter fun i ↦ a i < t).card

/-- The eigenvalue counting function `#{i : λᵢ(A) < t}` (with multiplicity). -/
noncomputable def eigCount (t : ℝ) : ℕ := countBelow Finset.univ hA.eigenvalues t

theorem eigCount_le_card (t : ℝ) : eigCount hA t ≤ Fintype.card n :=
  Finset.card_filter_le _ _

end CertifiedGaps.Spectral
