/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# Integer matrices as lists, for evaluation in the kernel

A `Matrix` is a function, and the kernel evaluates a function at each use: a power of a matrix
written with `Matrix` multiplication is recomputed entry by entry. This file gives square
integer matrices as lists of rows (`ListMat`), with products, sums and traces by structural
recursion that the kernel evaluates (`decide +kernel`), and the correspondence with `Matrix`
over `ℝ` (`toMat`, `toMat_mulL`, `toMat_addL`, `trace_toMat`).

## Powers with one insertion

For matrices `T`, `F` the sum `geom T F a = ∑_{i < a} T ^ i * F * T ^ (a - 1 - i)` is the
upper-right block of `[[T, F], [0, T]] ^ a`. The pairs `(T ^ a, geom T F a)` multiply as
`(P, K) (P', K') = (P P', P K' + K P')` (`geom_add`), so that `powBits` computes the pair at
exponent `a` by binary powering from the bits of `a`: `O(log a)` products of list matrices
(`toMat_powBits`).
-/

open Matrix Finset

namespace CertifiedGroundStates

/-! ### Powers with one insertion -/

section Geom

variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [Ring R]

/-- `∑_{i < a} T ^ i * F * T ^ (a - 1 - i)`: the powers of `T` with one factor replaced
by `F`. -/
def geom (T F : Matrix ι ι R) (a : ℕ) : Matrix ι ι R :=
  ∑ i ∈ range a, T ^ i * F * T ^ (a - 1 - i)

theorem geom_one (T F : Matrix ι ι R) : geom T F 1 = F := by
  simp [geom]

/-- The block-triangular product rule: `geom (a + b) = T ^ a * geom b + geom a * T ^ b`. -/
theorem geom_add (T F : Matrix ι ι R) (a b : ℕ) :
    geom T F (a + b) = T ^ a * geom T F b + geom T F a * T ^ b := by
  rw [geom, sum_range_add, add_comm]
  congr 1
  · rw [geom, mul_sum]
    refine sum_congr rfl fun i hi ↦ ?_
    have hi' := mem_range.1 hi
    rw [show a + b - 1 - (a + i) = b - 1 - i by omega, pow_add]
    simp only [Matrix.mul_assoc]
  · rw [geom, sum_mul]
    refine sum_congr rfl fun i hi ↦ ?_
    have hi' := mem_range.1 hi
    rw [show a + b - 1 - i = a - 1 - i + b by omega, pow_add]
    simp only [Matrix.mul_assoc]

end Geom

/-! ### List matrices -/

/-- A square integer matrix as a list of rows. -/
abbrev ListMat := List (List ℤ)

namespace ListMat

/-- The entry `(i, j)`, zero outside the lists. -/
def ent (X : ListMat) (i j : ℕ) : ℤ := (X.getD i []).getD j 0

/-- The `n × n` list matrix with entries `f i j`. -/
def tab (n : ℕ) (f : ℕ → ℕ → ℤ) : ListMat :=
  (List.range n).map fun i ↦ (List.range n).map fun j ↦ f i j

/-- The sum `∑_{k < n} f k`, by a left fold. -/
def sumRange (n : ℕ) (f : ℕ → ℤ) : ℤ := (List.range n).foldl (fun a k ↦ a + f k) 0

/-- The product of two `n × n` list matrices. -/
def mulL (n : ℕ) (X Y : ListMat) : ListMat :=
  tab n fun i j ↦ sumRange n fun k ↦ ent X i k * ent Y k j

/-- The sum of two `n × n` list matrices. -/
def addL (n : ℕ) (X Y : ListMat) : ListMat := tab n fun i j ↦ ent X i j + ent Y i j

/-- The trace of an `n × n` list matrix. -/
def trL (n : ℕ) (X : ListMat) : ℤ := sumRange n fun k ↦ ent X k k

/-- The product of pairs `(P, K) (P', K') = (P P', P K' + K P')`. -/
def pmul (n : ℕ) (X Y : ListMat × ListMat) : ListMat × ListMat :=
  (mulL n X.1 Y.1, addL n (mulL n X.1 Y.2) (mulL n X.2 Y.1))

/-- One step of binary powering: square, then multiply by the base if the bit is set. -/
def powStep (n : ℕ) (b : ListMat × ListMat) (acc : ListMat × ListMat) (bit : Bool) :
    ListMat × ListMat :=
  if bit then pmul n (pmul n acc acc) b else pmul n acc acc

/-- Binary powering of the pair `b`: the exponent has the binary digits `1 :: bits`, most
significant first. -/
def powBits (n : ℕ) (b : ListMat × ListMat) (bits : List Bool) : ListMat × ListMat :=
  bits.foldl (powStep n b) b

/-- The exponent with binary digits `1 :: bits`, most significant first. -/
def expOf (bits : List Bool) : ℕ :=
  bits.foldl (fun a bit ↦ if bit then a + a + 1 else a + a) 1

theorem sumRange_eq (n : ℕ) (f : ℕ → ℤ) : sumRange n f = ∑ k ∈ range n, f k := by
  unfold sumRange
  induction n with
  | zero => simp
  | succ n ih => rw [List.range_succ, List.foldl_append, ih, sum_range_succ]; rfl

theorem ent_tab {n : ℕ} (f : ℕ → ℕ → ℤ) {i j : ℕ} (hi : i < n) (hj : j < n) :
    ent (tab n f) i j = f i j := by
  simp [ent, tab, List.getD_eq_getElem?_getD, hi, hj]

/-! ### Correspondence with `Matrix` -/

variable {ι : Type*} {n : ℕ} (e : ι ≃ Fin n)

/-- The real matrix of a list matrix, with rows and columns indexed through `e : ι ≃ Fin n`. -/
def toMat (X : ListMat) : Matrix ι ι ℝ := of fun p q ↦ ((ent X (e p) (e q) : ℤ) : ℝ)

theorem toMat_apply (X : ListMat) (p q : ι) : toMat e X p q = ((ent X (e p) (e q) : ℤ) : ℝ) :=
  rfl

theorem toMat_addL (X Y : ListMat) : toMat e (addL n X Y) = toMat e X + toMat e Y := by
  ext p q
  rw [toMat_apply, addL, ent_tab _ (e p).isLt (e q).isLt]
  push_cast
  rfl

variable [Fintype ι]

theorem sum_equiv_range (f : ℕ → ℝ) : ∑ p : ι, f (e p) = ∑ k ∈ range n, f k := by
  rw [← Fin.sum_univ_eq_sum_range]
  exact e.sum_comp fun k : Fin n ↦ f k

theorem toMat_mulL (X Y : ListMat) : toMat e (mulL n X Y) = toMat e X * toMat e Y := by
  ext p q
  rw [toMat_apply, mulL, ent_tab _ (e p).isLt (e q).isLt, sumRange_eq, Matrix.mul_apply]
  push_cast
  exact (sum_equiv_range e fun k ↦ ((ent X (e p) k : ℤ) : ℝ) * ((ent Y k (e q) : ℤ) : ℝ)).symm

theorem trace_toMat (X : ListMat) : trace (toMat e X) = ((trL n X : ℤ) : ℝ) := by
  rw [trL, sumRange_eq, trace]
  push_cast
  exact sum_equiv_range e fun k ↦ ((ent X k k : ℤ) : ℝ)

/-- The trace of a product, as used in the moment formulas. -/
theorem trace_toMat_mul (X Y : ListMat) :
    trace (toMat e X * toMat e Y) = ((trL n (mulL n X Y) : ℤ) : ℝ) := by
  rw [← toMat_mulL, trace_toMat]

/-! ### Binary powering -/

variable [DecidableEq ι] (T F : Matrix ι ι ℝ)

/-- The pair `X` of list matrices represents `(T ^ a, geom T F a)`. -/
def Rep (X : ListMat × ListMat) (a : ℕ) : Prop :=
  toMat e X.1 = T ^ a ∧ toMat e X.2 = geom T F a

variable {e T F}

theorem Rep.pmul {X Y : ListMat × ListMat} {a b : ℕ} (hX : Rep e T F X a) (hY : Rep e T F Y b) :
    Rep e T F (pmul n X Y) (a + b) := by
  refine ⟨?_, ?_⟩
  · rw [ListMat.pmul, toMat_mulL, hX.1, hY.1, pow_add]
  · rw [ListMat.pmul, toMat_addL, toMat_mulL, toMat_mulL, hX.1, hY.2, hX.2, hY.1, geom_add]

theorem Rep.base {TL FL : ListMat} (hT : toMat e TL = T) (hF : toMat e FL = F) :
    Rep e T F (TL, FL) 1 :=
  ⟨by rw [hT, pow_one], by rw [hF, geom_one]⟩

theorem Rep.foldl {b : ListMat × ListMat} (hb : Rep e T F b 1) (bits : List Bool) :
    ∀ {acc : ListMat × ListMat} {a : ℕ}, Rep e T F acc a →
      Rep e T F (bits.foldl (powStep n b) acc)
        (bits.foldl (fun a bit ↦ if bit then a + a + 1 else a + a) a) := by
  induction bits with
  | nil => exact fun h ↦ h
  | cons bit bits ih =>
    intro acc a h
    rw [List.foldl_cons, List.foldl_cons]
    apply ih
    cases bit
    · exact h.pmul h
    · exact (h.pmul h).pmul hb

/-- **Binary powering is correct**: `powBits n (TL, FL) bits` represents
`(T ^ a, geom T F a)` at `a = expOf bits`. -/
theorem toMat_powBits {TL FL : ListMat} (hT : toMat e TL = T) (hF : toMat e FL = F)
    (bits : List Bool) : Rep e T F (powBits n (TL, FL) bits) (expOf bits) :=
  Rep.foldl (Rep.base hT hF) bits (Rep.base hT hF)

end ListMat

end CertifiedGroundStates
