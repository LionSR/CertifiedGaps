/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.RingMPSVariance
import CertifiedGroundStates.ListMatrix

/-!
# Kernel evaluation of the moments of an integer ring matrix-product state

`CertifiedGroundStates.ringMPS_moments` writes the norm, the energy and the second moment of the
energy of
a ring matrix-product state as traces of products of real matrices on the doubled bond space.
For a tensor and a bond matrix with integer entries those traces are integers. This file
computes them with the list matrices of `CertifiedGroundStates.ListMatrix`, which the kernel
evaluates,
and proves that the result is the three moments (`ringMPS_momentsZ`): no number is supplied
from outside.

## Main definitions

* `transferZ`, `bondBlockZ`, `rightTransferZ`, `leftTransferZ`, `sqTransferZ`,
  `overlapTransferZ`: the transfer blocks of `RingMPS.lean` and `RingMPSVariance.lean` over `ℤ`.
* `realTensor A`, `complexBond B`: the integer tensor and bond matrix cast to `ℝ` and `ℂ`.
* `ListMat.listOf e M`: the list matrix of an integer matrix, through `e : ι ≃ Fin n`.
* `momentsZ`: the integers `(N, E, S)` with `N = Tr T^L`, `E = L Tr(F' T^(L-2))`,
  `S = L (Tr(E₂ T^(L-2)) + 2 Tr(E₃ T^(L-3)) + Tr(F K))`, where
  `K = ∑_{i + j = L - 4} T^i F' T^j` and `(T^(L-3), K)` come from binary powering.

## Main result

* `ringMPS_momentsZ`: for `L = k + 4` and `bits` the binary digits of `L - 3`,
  `‖ψ‖² = N`, `⟨ψ, H ψ⟩ = E`, `‖H ψ‖² = S` for `ψ = ringMPS (realTensor A) L` and
  `H = ringHamiltonian (complexBond B) L`.
-/

open Matrix Finset
open scoped Kronecker

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral ListMat

/-! ### Transfer blocks over the integers -/

section IntBlocks

variable {d : Type} [Fintype d] {χ : Type} [Fintype χ]
variable (A : d → Matrix χ χ ℤ) (B : Matrix (d × d) (d × d) ℤ)

/-- The transfer matrix `∑ₐ A a ⊗ A a` over `ℤ`. -/
def transferZ : Matrix (χ × χ) (χ × χ) ℤ := ∑ a, A a ⊗ₖ A a

/-- The two-site block `C a b = ∑ B (a, b) (a', b') (A a' * A b')` over `ℤ`. -/
def bondBlockZ (a b : d) : Matrix χ χ ℤ := ∑ a', ∑ b', B (a, b) (a', b') • (A a' * A b')

/-- The block `F' = ∑ (A a * A b) ⊗ C a b` over `ℤ`. -/
def rightTransferZ : Matrix (χ × χ) (χ × χ) ℤ :=
  ∑ a, ∑ b, (A a * A b) ⊗ₖ bondBlockZ A B a b

/-- The block `F = ∑ C a b ⊗ (A a * A b)` over `ℤ`. -/
def leftTransferZ : Matrix (χ × χ) (χ × χ) ℤ :=
  ∑ a, ∑ b, bondBlockZ A B a b ⊗ₖ (A a * A b)

/-- The block `E₂ = ∑ C a b ⊗ C a b` over `ℤ`. -/
def sqTransferZ : Matrix (χ × χ) (χ × χ) ℤ :=
  ∑ a, ∑ b, bondBlockZ A B a b ⊗ₖ bondBlockZ A B a b

/-- The block `E₃ = ∑ (C a b * A c) ⊗ (A a * C b c)` over `ℤ`. -/
def overlapTransferZ : Matrix (χ × χ) (χ × χ) ℤ :=
  ∑ a, ∑ b, ∑ c, (bondBlockZ A B a b * A c) ⊗ₖ (A a * bondBlockZ A B b c)

/-- The integer tensor with real entries. -/
def realTensor (a : d) : Matrix χ χ ℝ := (A a).map (↑)

/-- The integer bond matrix with complex entries. -/
def complexBond : Matrix (d × d) (d × d) ℂ := B.map (↑)

omit [Fintype d] in
/-- The complex cast of an integer bond matrix has real entries. -/
theorem complexBond_im (p q : d × d) : (complexBond B p q).im = 0 := by
  simp [complexBond]

/-- The entrywise cast `ℤ → ℝ` of a matrix. -/
abbrev castR {m : Type*} (M : Matrix m m ℤ) : Matrix m m ℝ := M.map (↑)

theorem castR_mul {m : Type*} [Fintype m] (M N : Matrix m m ℤ) :
    castR (M * N) = castR M * castR N := by
  ext i j
  simp [Matrix.mul_apply]

theorem castR_add {m : Type*} (M N : Matrix m m ℤ) : castR (M + N) = castR M + castR N := by
  ext i j
  simp

theorem castR_sum {m κ : Type*} (s : Finset κ) (M : κ → Matrix m m ℤ) :
    castR (∑ x ∈ s, M x) = ∑ x ∈ s, castR (M x) := by
  ext i j
  simp [Matrix.sum_apply]

omit [Fintype χ] in
theorem castR_kronecker (M N : Matrix χ χ ℤ) : castR (M ⊗ₖ N) = castR M ⊗ₖ castR N := by
  ext ⟨i, i'⟩ ⟨j, j'⟩
  simp

theorem castR_zsmul {m : Type*} (z : ℤ) (M : Matrix m m ℤ) :
    castR (z • M) = (z : ℝ) • castR M := by
  ext i j
  simp

omit [Fintype χ] in
theorem transfer_realTensor : transfer (realTensor A) = castR (transferZ A) := by
  simp only [transfer, transferZ, castR_sum, castR_kronecker]
  rfl

theorem bondBlock_realTensor (a b : d) :
    bondBlock (realTensor A) (complexBond B) a b = castR (bondBlockZ A B a b) := by
  simp only [bondBlock, bondBlockZ, castR_sum, castR_zsmul, castR_mul]
  refine sum_congr rfl fun a' _ ↦ sum_congr rfl fun b' _ ↦ ?_
  simp [complexBond, realTensor]

theorem rightTransfer_realTensor :
    rightTransfer (realTensor A) (complexBond B) = castR (rightTransferZ A B) := by
  simp only [rightTransfer, rightTransferZ, castR_sum, castR_kronecker, castR_mul,
    bondBlock_realTensor]
  rfl

theorem leftTransfer_realTensor :
    leftTransfer (realTensor A) (complexBond B) = castR (leftTransferZ A B) := by
  simp only [leftTransfer, leftTransferZ, castR_sum, castR_kronecker, castR_mul,
    bondBlock_realTensor]
  rfl

theorem sqTransfer_realTensor :
    sqTransfer (realTensor A) (complexBond B) = castR (sqTransferZ A B) := by
  simp only [sqTransfer, sqTransferZ, castR_sum, castR_kronecker, bondBlock_realTensor]

theorem overlapTransfer_realTensor :
    overlapTransfer (realTensor A) (complexBond B) = castR (overlapTransferZ A B) := by
  simp only [overlapTransfer, overlapTransferZ, castR_sum, castR_kronecker, castR_mul,
    bondBlock_realTensor]
  rfl

end IntBlocks

/-! ### Integer matrices as list matrices -/

namespace ListMat

variable {ι : Type*} {n : ℕ} (e : ι ≃ Fin n)

/-- The list matrix of an integer matrix, with rows and columns indexed through
`e : ι ≃ Fin n`. -/
def listOf (M : Matrix ι ι ℤ) : ListMat :=
  tab n fun i j ↦ if h : i < n ∧ j < n then M (e.symm ⟨i, h.1⟩) (e.symm ⟨j, h.2⟩) else 0

theorem toMat_listOf (M : Matrix ι ι ℤ) : toMat e (listOf e M) = castR M := by
  ext p q
  rw [toMat_apply, listOf, ent_tab _ (e p).isLt (e q).isLt,
    dite_eq_left_of_eq_true (eq_true ⟨(e p).isLt, (e q).isLt⟩)]
  simp

/-- The integer moments `(N, E, S)` of a ring matrix-product state on `L` sites from its five
transfer blocks as list matrices; `bits` are the binary digits of `L - 3` after the leading
one. -/
def momentsZ (n L : ℕ) (TL FpL FL E2L E3L : ListMat) (bits : List Bool) : ℤ × ℤ × ℤ :=
  let p := powBits n (TL, FpL) bits
  let PT := mulL n p.1 TL
  (trL n (mulL n (mulL n PT TL) TL),
    (L : ℤ) * trL n (mulL n FpL PT),
    (L : ℤ) * (trL n (mulL n E2L PT) + 2 * trL n (mulL n E3L p.1) + trL n (mulL n FL p.2)))

end ListMat

/-! ### The moments of an integer ring state -/

section Moments

variable {d : Type} [Fintype d] [DecidableEq d] {χ : Type} [Fintype χ] [DecidableEq χ]
variable (A : d → Matrix χ χ ℤ) (B : Matrix (d × d) (d × d) ℤ) {n : ℕ} (e : χ × χ ≃ Fin n)

/-- The integer moments of the ring state of the integer tensor `A` for the bond matrix `B`. -/
def ringMomentsZ (L : ℕ) (bits : List Bool) : ℤ × ℤ × ℤ :=
  momentsZ n L (listOf e (transferZ A)) (listOf e (rightTransferZ A B))
    (listOf e (leftTransferZ A B)) (listOf e (sqTransferZ A B))
    (listOf e (overlapTransferZ A B)) bits

/-- **The three moments of an integer ring matrix-product state, computed on lists.** On
`L = k + 4` sites, with `bits` the binary digits of `L - 3 = k + 1` after the leading one,
the norm, the energy and the second moment of the energy of `ringMPS (realTensor A) L` for
`ringHamiltonian (complexBond B) L` are the three integers `ringMomentsZ A B e L bits`. -/
theorem ringMPS_momentsZ (k : ℕ) (bits : List Bool) (hbits : expOf bits = k + 1) :
    nsq (ringMPS (realTensor A) (k + 4)) = ((ringMomentsZ A B e (k + 4) bits).1 : ℝ) ∧
    qform (ringHamiltonian (complexBond B) (k + 4)) (ringMPS (realTensor A) (k + 4)) =
      ((ringMomentsZ A B e (k + 4) bits).2.1 : ℝ) ∧
    nsq (ringHamiltonian (complexBond B) (k + 4) *ᵥ ringMPS (realTensor A) (k + 4)) =
      ((ringMomentsZ A B e (k + 4) bits).2.2 : ℝ) := by
  obtain ⟨h0, h1, h2⟩ := ringMPS_moments (realTensor A) (complexBond B) k (complexBond_im B)
  set T := transfer (realTensor A) with hT
  set Fp := rightTransfer (realTensor A) (complexBond B) with hFp
  have eT : toMat e (listOf e (transferZ A)) = T := by
    rw [toMat_listOf, hT, transfer_realTensor]
  have eFp : toMat e (listOf e (rightTransferZ A B)) = Fp := by
    rw [toMat_listOf, hFp, rightTransfer_realTensor]
  have eF : toMat e (listOf e (leftTransferZ A B)) =
      leftTransfer (realTensor A) (complexBond B) := by
    rw [toMat_listOf, leftTransfer_realTensor]
  have eE2 : toMat e (listOf e (sqTransferZ A B)) =
      sqTransfer (realTensor A) (complexBond B) := by
    rw [toMat_listOf, sqTransfer_realTensor]
  have eE3 : toMat e (listOf e (overlapTransferZ A B)) =
      overlapTransfer (realTensor A) (complexBond B) := by
    rw [toMat_listOf, overlapTransfer_realTensor]
  have hrep := toMat_powBits (e := e) eT eFp bits
  rw [hbits] at hrep
  obtain ⟨hP, hK⟩ := hrep
  set p := powBits n (listOf e (transferZ A), listOf e (rightTransferZ A B)) bits with hp
  have hPT : toMat e (mulL n p.1 (listOf e (transferZ A))) = T ^ (k + 2) := by
    rw [toMat_mulL, hP, eT, ← pow_succ]
  have hsum : ∑ i ∈ range (k + 1), trace (leftTransfer (realTensor A) (complexBond B) * T ^ i *
      Fp * T ^ (k - i)) =
      trace (leftTransfer (realTensor A) (complexBond B) * geom T Fp (k + 1)) := by
    rw [geom, mul_sum, trace_sum]
    refine sum_congr rfl fun i _ ↦ ?_
    rw [Nat.add_sub_cancel]
    simp only [Matrix.mul_assoc]
  refine ⟨?_, ?_, ?_⟩
  · rw [h0, ringMomentsZ, momentsZ, ← trace_toMat e, toMat_mulL, toMat_mulL, hPT, eT,
      ← pow_succ, ← pow_succ]
  · rw [h1, ← rightTransfer_eq_twoSiteTransfer, ← hFp, ringMomentsZ, momentsZ]
    push_cast
    rw [← trace_toMat_mul e, eFp, hPT]
  · rw [h2, hsum, ringMomentsZ, momentsZ]
    push_cast
    rw [← trace_toMat_mul e, ← trace_toMat_mul e, ← trace_toMat_mul e, eE2, eE3, eF, hPT, hP,
      hK]

end Moments

end CertifiedGroundStates
