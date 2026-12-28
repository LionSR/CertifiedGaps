/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.RingMPS
import CertifiedGroundStates.SpinOneSzFrame

/-!
# The second moment of the energy in a ring matrix-product state

For a real tensor `A : d → Matrix χ χ ℝ`, the ring state `ψ = ringMPS A L` and a two-site
operator `B` with real entries, this file proves the transfer-matrix formula for
`⟨ψ, H² ψ⟩ = ‖H ψ‖²`, `H = ringHamiltonian B L = ∑ⱼ B_{j,j+1}`. Together with `nsq_ringMPS` and
`qform_ringHamiltonian_ringMPS` it turns the energy and variance bounds of a trial state into
inequalities between traces of products of matrices on the doubled bond space `χ × χ`.

## The formula

`(H ψ)(σ) = ∑ⱼ Tr (A (σ 0) ⋯ C (σ j) (σ (j+1)) ⋯ A (σ (L-1)))`, where the two-site block
`C a b = ∑ B (a, b) (a', b') • (A a' * A b')` (`bondBlock`) replaces `A (σ j) * A (σ (j+1))`.
With `T = transfer A`, translation invariance gives `‖H ψ‖² = L ∑ₘ ⟨B₀₁ ψ, B_{m,m+1} ψ⟩`, and
on a ring of `L = n + 4` sites

* `m = 0` contributes `Tr (E₂ T ^ (n + 2))`, `E₂ = ∑ C a b ⊗ C a b` (`sqTransfer`);
* `m = 1` and `m = L - 1` (bonds sharing one site with the bond `0 → 1`) contribute
  `Tr (E₃ T ^ (n + 1))` each, `E₃ = ∑ (C a b * A c) ⊗ (A a * C b c)` (`overlapTransfer`);
* `m = i + 2`, `0 ≤ i ≤ n` (disjoint bonds) contributes `Tr (F T ^ i F' T ^ (n - i))`,
  `F = ∑ C a b ⊗ (A a * A b)` (`leftTransfer`), `F' = ∑ (A a * A b) ⊗ C a b`
  (`rightTransfer`, equal to `twoSiteTransfer A B`).

## Main results

* `bondProd`, `bondAmp`: the product and the amplitude of `B_{j,k} ψ`, and their recursions
  `bondProd_succ_cons`, `bondProd_zero_one_cons`.
* `sum_trace_mul_bondProd`: the sum over configurations of a ring amplitude times an amplitude
  with a bond inserted at an arbitrary position, with free left boundary matrices.
* `bondGram_zero_zero`, `bondGram_zero_one`, `bondGram_zero_last`, `bondGram_zero_disjoint`:
  the four kinds of overlaps `⟨B₀₁ ψ, B_{m,m+1} ψ⟩`.
* `nsq_ringHamiltonian_mulVec_ringMPS`: the assembled formula for `‖H ψ‖²`.
* `ringMPS_moments`, `trialBounds_ringMPS`: the three moments of the ring state, and the
  reduction of `TrialBounds` for the spin-one Heisenberg ring in the `S^z` basis to
  inequalities between traces.
-/

open Matrix Finset
open scoped Kronecker

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

/-! ### Embedded two-site operators and the first site -/

section BondOp

variable {d : Type} [DecidableEq d]

/-- A two-site operator on the sites `j + 1, k + 1` acts as the identity on the first site. -/
theorem bondOp_succ_cons {n : ℕ} (j k : Fin n) (B : Matrix (d × d) (d × d) ℂ) (a a' : d)
    (s s' : Fin n → d) :
    bondOp j.succ k.succ B (Fin.cons a s : Fin (n + 1) → d) (Fin.cons a' s') =
      if a = a' then bondOp j k B s s' else 0 := by
  have h : (∀ i : Fin (n + 1), i ≠ j.succ → i ≠ k.succ →
      (Fin.cons a s : Fin (n + 1) → d) i = (Fin.cons a' s' : Fin (n + 1) → d) i) ↔
      a = a' ∧ ∀ i, i ≠ j → i ≠ k → s i = s' i := by
    constructor
    · intro h
      refine ⟨?_, fun i hj hk ↦ ?_⟩
      · simpa using h 0 (Fin.succ_ne_zero _).symm (Fin.succ_ne_zero _).symm
      · simpa using h i.succ (by simpa using hj) (by simpa using hk)
    · rintro ⟨rfl, h⟩ i hj hk
      induction i using Fin.cases with
      | zero => simp
      | succ i => simpa using h i (by simpa using hj) (by simpa using hk)
  simp only [bondOp, of_apply, h, Fin.cons_succ]
  by_cases ha : a = a' <;> simp [ha]

end BondOp

/-! ### Transfer blocks -/

section Blocks

variable {d : Type} [Fintype d] {χ : Type*} [Fintype χ] [DecidableEq χ]

/-- The two-site block `C a b = ∑ Re B (a, b) (a', b') • (A a' * A b')` that replaces
`A a * A b` in the amplitudes of `B ψ`. -/
def bondBlock (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) (a b : d) : Matrix χ χ ℝ :=
  ∑ a', ∑ b', (B (a, b) (a', b')).re • (A a' * A b')

/-- The transfer block `E₂ = ∑ C a b ⊗ C a b` of `B†B` on one bond. -/
def sqTransfer (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) :
    Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, ∑ b, bondBlock A B a b ⊗ₖ bondBlock A B a b

/-- The three-site transfer block `E₃ = ∑ (C a b * A c) ⊗ (A a * C b c)` of two bonds sharing
one site. -/
def overlapTransfer (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) :
    Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, ∑ b, ∑ c, (bondBlock A B a b * A c) ⊗ₖ (A a * bondBlock A B b c)

/-- The transfer block `F = ∑ C a b ⊗ (A a * A b)`: the bond acts in the first factor. -/
def leftTransfer (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) :
    Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, ∑ b, bondBlock A B a b ⊗ₖ (A a * A b)

/-- The transfer block `F' = ∑ (A a * A b) ⊗ C a b`: the bond acts in the second factor. -/
def rightTransfer (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ) :
    Matrix (χ × χ) (χ × χ) ℝ :=
  ∑ a, ∑ b, (A a * A b) ⊗ₖ bondBlock A B a b

omit [DecidableEq χ] in
/-- The block `F'` is the two-site transfer matrix of `RingMPS.lean`. -/
theorem rightTransfer_eq_twoSiteTransfer (A : d → Matrix χ χ ℝ)
    (B : Matrix (d × d) (d × d) ℂ) : rightTransfer A B = twoSiteTransfer A B := by
  simp only [rightTransfer, twoSiteTransfer, bondBlock]
  refine sum_congr rfl fun a _ ↦ sum_congr rfl fun b _ ↦ ?_
  ext ⟨i, i'⟩ ⟨j, j'⟩
  simp [Matrix.sum_apply, Finset.mul_sum, mul_left_comm]

end Blocks

/-! ### Amplitudes of an embedded bond applied to the ring state -/

section BondAmp

variable {d : Type} [Fintype d] [DecidableEq d] {χ : Type*} [Fintype χ] [DecidableEq χ]
variable (A : d → Matrix χ χ ℝ)

/-- The matrix whose trace is the amplitude of `B_{j,k} ψ` at the configuration `s`:
`∑ₜ Re (B_{j,k}) s t • (A (t 0) * ⋯ * A (t (L - 1)))`. -/
def bondProd {L : ℕ} (j k : Fin L) (B : Matrix (d × d) (d × d) ℂ) (s : Fin L → d) :
    Matrix χ χ ℝ :=
  ∑ t, (bondOp j k B s t).re • ringProd A t

/-- The real amplitude of `B_{j,k} ψ` at the configuration `s`. -/
def bondAmp {L : ℕ} (j k : Fin L) (B : Matrix (d × d) (d × d) ℂ) (s : Fin L → d) : ℝ :=
  trace (bondProd A j k B s)

/-- The amplitude of `B_{j,k} ψ` as a sum over configurations. -/
theorem bondAmp_eq_sum {L : ℕ} (j k : Fin L) (B : Matrix (d × d) (d × d) ℂ) (s : Fin L → d) :
    bondAmp A j k B s = ∑ t, (bondOp j k B s t).re * ringAmp A L t := by
  simp [bondAmp, bondProd, trace_sum, ringAmp]

/-- A bond that does not touch the first site leaves the first matrix in place. -/
theorem bondProd_succ_cons {n : ℕ} (j k : Fin n) (B : Matrix (d × d) (d × d) ℂ) (a : d)
    (s : Fin n → d) :
    bondProd A j.succ k.succ B (Fin.cons a s : Fin (n + 1) → d) =
      A a * bondProd A j k B s := by
  simp only [bondProd, sum_fin_cons, bondOp_succ_cons, ringProd_cons]
  rw [Finset.sum_eq_single a (fun a' _ h ↦ by simp [Ne.symm h])
    (fun h ↦ (h (mem_univ a)).elim)]
  simp [Finset.mul_sum]

/-- A bond on the first two sites replaces `A a * A b` by the block `C a b`. -/
theorem bondProd_zero_one_cons {n : ℕ} (B : Matrix (d × d) (d × d) ℂ) (a b : d)
    (r : Fin n → d) :
    bondProd A (0 : Fin (n + 2)) 1 B (Fin.cons a (Fin.cons b r)) =
      bondBlock A B a b * ringProd A r := by
  simp only [bondProd, sum_fin_cons, bondOp_zero_one_cons, ringProd_cons, bondBlock,
    Finset.sum_mul]
  refine sum_congr rfl fun a' _ ↦ sum_congr rfl fun b' _ ↦ ?_
  rw [Finset.sum_eq_single r (fun r' _ h ↦ by simp [Ne.symm h])
    (fun h ↦ (h (mem_univ r)).elim)]
  simp [Matrix.mul_assoc]

omit [DecidableEq d] in
/-- The sum over configurations of two amplitudes with free boundary matrices `X`, `Y`:
`∑ᵣ Tr (X P(r)) Tr (Y P(r)) = Tr ((X ⊗ Y) T ^ n)`. -/
theorem sum_trace_mul_ringProd (n : ℕ) (X Y : Matrix χ χ ℝ) :
    ∑ r : Fin n → d, trace (X * ringProd A r) * trace (Y * ringProd A r) =
      trace (X ⊗ₖ Y * transfer A ^ n) := by
  rw [← sum_ringProd_kronecker_self, Finset.mul_sum, trace_sum]
  refine sum_congr rfl fun r _ ↦ ?_
  rw [← mul_kronecker_mul, trace_kronecker]

/-- The bond on the first two sites, with free boundary matrices:
`∑ₛ Tr (X P(s)) Tr (Y P_B(s)) = Tr ((X ⊗ Y) F' T ^ N)`. -/
theorem sum_trace_mul_bondProd_zero (N : ℕ) (B : Matrix (d × d) (d × d) ℂ)
    (X Y : Matrix χ χ ℝ) :
    ∑ s : Fin (N + 2) → d, trace (X * ringProd A s) * trace (Y * bondProd A 0 1 B s) =
      trace (X ⊗ₖ Y * rightTransfer A B * transfer A ^ N) := by
  simp only [sum_fin_cons, ringProd_cons, bondProd_zero_one_cons, ← Matrix.mul_assoc,
    sum_trace_mul_ringProd]
  simp only [rightTransfer, Finset.mul_sum, Finset.sum_mul, trace_sum, mul_kronecker_mul,
    Matrix.mul_assoc]

/-- **A bond inserted at an arbitrary position.** For the bond `j → j + 1` of an open segment of
`N + 2` sites and free boundary matrices `X`, `Y`,
`∑ₛ Tr (X P(s)) Tr (Y P_B(s)) = Tr ((X ⊗ Y) T ^ j F' T ^ (N - j))`. -/
theorem sum_trace_mul_bondProd (B : Matrix (d × d) (d × d) ℂ) :
    ∀ (N : ℕ) (j : Fin (N + 1)) (X Y : Matrix χ χ ℝ),
      ∑ s : Fin (N + 2) → d, trace (X * ringProd A s) *
          trace (Y * bondProd A j.castSucc j.succ B s) =
        trace (X ⊗ₖ Y * transfer A ^ (j : ℕ) * rightTransfer A B * transfer A ^ (N - j))
  | 0, j, X, Y => by
    obtain rfl : j = 0 := Fin.fin_one_eq_zero j
    simpa using sum_trace_mul_bondProd_zero A 0 B X Y
  | N + 1, j, X, Y => by
    induction j using Fin.cases with
    | zero => simpa using sum_trace_mul_bondProd_zero A (N + 1) B X Y
    | succ j =>
      have hj : j.succ.castSucc = j.castSucc.succ := rfl
      rw [sum_fin_cons]
      simp only [hj, ringProd_cons, bondProd_succ_cons, ← Matrix.mul_assoc,
        sum_trace_mul_bondProd B N j]
      simp only [Fin.val_succ, Nat.add_sub_add_right, pow_succ', transfer, Finset.mul_sum,
        Finset.sum_mul, trace_sum, mul_kronecker_mul, Matrix.mul_assoc]

/-- Relabeling the sites by a permutation that preserves the ring amplitudes moves the bond. -/
theorem bondAmp_comp_perm {L : ℕ} (e : Equiv.Perm (Fin L))
    (he : ∀ s, ringAmp A L (s ∘ e) = ringAmp A L s) (j k : Fin L)
    (B : Matrix (d × d) (d × d) ℂ) (s : Fin L → d) :
    bondAmp A j k B (s ∘ e) = bondAmp A (e j) (e k) B s := by
  let E : (Fin L → d) ≃ (Fin L → d) := e.symm.arrowCongr (Equiv.refl d)
  have hE : ∀ σ, E σ = σ ∘ e := fun _ ↦ rfl
  rw [bondAmp_eq_sum, bondAmp_eq_sum, ← E.sum_comp]
  simp only [hE, he, bondOp_comp_perm]

end BondAmp

/-! ### Overlaps of two bonds applied to the ring state -/

section Gram

variable {d : Type} [Fintype d] [DecidableEq d] {χ : Type*} [Fintype χ] [DecidableEq χ]
variable (A : d → Matrix χ χ ℝ) (B : Matrix (d × d) (d × d) ℂ)

/-- The overlap `⟨B_{j,j+1} ψ, B_{k,k+1} ψ⟩` of two ring bonds applied to the ring state (for a
bond matrix with real entries). -/
def bondGram (L : ℕ) (j k : Fin L) : ℝ :=
  ∑ s, bondAmp A j (finRotate L j) B s * bondAmp A k (finRotate L k) B s

/-- The overlaps are symmetric. -/
theorem bondGram_comm (L : ℕ) (j k : Fin L) : bondGram A B L j k = bondGram A B L k j :=
  sum_congr rfl fun _ _ ↦ mul_comm _ _

/-- The overlaps are translation invariant. -/
theorem bondGram_finRotate (L : ℕ) (j k : Fin L) :
    bondGram A B L (finRotate L j) (finRotate L k) = bondGram A B L j k := by
  let E : (Fin L → d) ≃ (Fin L → d) := (finRotate L).symm.arrowCongr (Equiv.refl d)
  have hE : ∀ σ, E σ = σ ∘ finRotate L := fun _ ↦ rfl
  symm
  rw [bondGram, bondGram, ← E.sum_comp]
  simp only [hE, bondAmp_comp_perm A (finRotate L) (ringAmp_comp_finRotate A)]

/-- On a ring, the overlap of the bonds at `j` and `k` depends on `k - j` only. -/
theorem bondGram_eq_zero_sub (N : ℕ) (j k : Fin (N + 1)) :
    bondGram A B (N + 1) j k = bondGram A B (N + 1) 0 (k - j) := by
  induction j using Fin.induction generalizing k with
  | zero => rw [sub_zero]
  | succ i ih =>
    have h1 : finRotate (N + 1) i.castSucc = i.succ := finRotate_of_lt i.isLt
    have h2 : finRotate (N + 1) (k - 1) = k := by
      rw [finRotate_apply, sub_add_cancel]
    have h3 : k - i.succ = k - 1 - i.castSucc := by
      rw [← Fin.coeSucc_eq_succ]
      abel
    rw [← h1, ← h2, bondGram_finRotate, ih, h2, h1, h3]

/-- The sum of all overlaps is the ring length times the overlaps with the bond at `0`. -/
theorem sum_bondGram (N : ℕ) :
    ∑ j, ∑ k, bondGram A B (N + 1) j k = (N + 1 : ℕ) * ∑ m, bondGram A B (N + 1) 0 m := by
  have h : ∀ j : Fin (N + 1),
      ∑ k, bondGram A B (N + 1) j k = ∑ m, bondGram A B (N + 1) 0 m := fun j ↦ by
    simp only [bondGram_eq_zero_sub A B N j]
    exact (Equiv.subRight j).sum_comp fun m ↦ bondGram A B (N + 1) 0 m
  simp only [h, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]

/-- **The same bond twice**: `⟨B₀₁ ψ, B₀₁ ψ⟩ = Tr (E₂ T ^ N)` on the ring of `N + 2` sites. -/
theorem bondGram_zero_zero (N : ℕ) :
    bondGram A B (N + 2) 0 0 = trace (sqTransfer A B * transfer A ^ N) := by
  simp only [bondGram, finRotate_apply_zero, bondAmp, sum_fin_cons, bondProd_zero_one_cons,
    sum_trace_mul_ringProd]
  simp only [sqTransfer, Finset.sum_mul, trace_sum]

/-- **Bonds sharing one site**: `⟨B₀₁ ψ, B₁₂ ψ⟩ = Tr (E₃ T ^ N)` on the ring of `N + 3`
sites. -/
theorem bondGram_zero_one (N : ℕ) :
    bondGram A B (N + 3) 0 1 = trace (overlapTransfer A B * transfer A ^ N) := by
  have h1 : finRotate (N + 3) 1 = (1 : Fin (N + 2)).succ :=
    finRotate_of_lt (k := 1) (by omega)
  have h0 : (1 : Fin (N + 3)) = (0 : Fin (N + 2)).succ := rfl
  rw [bondGram, finRotate_apply_zero, h1]
  nth_rewrite 2 [h0]
  simp only [bondAmp, sum_fin_cons, bondProd_zero_one_cons, bondProd_succ_cons, ringProd_cons,
    ← Matrix.mul_assoc, sum_trace_mul_ringProd]
  simp only [overlapTransfer, Finset.sum_mul, trace_sum]

/-- **The closing bond**: the bond `L - 1 → 0` overlaps the bond `0 → 1` as the bond `1 → 2`
does. -/
theorem bondGram_zero_last (N : ℕ) :
    bondGram A B (N + 3) 0 (Fin.last (N + 2)) = bondGram A B (N + 3) 0 1 := by
  rw [bondGram_comm A B _ 0 1, ← bondGram_finRotate A B _ 0 (Fin.last (N + 2)),
    finRotate_last, finRotate_apply_zero]

/-- **Disjoint bonds**: `⟨B₀₁ ψ, B_{j+2,j+3} ψ⟩ = Tr (F T ^ j F' T ^ (N - j))` on the ring of
`N + 4` sites, `0 ≤ j ≤ N`. -/
theorem bondGram_zero_disjoint (N : ℕ) (j : Fin (N + 1)) :
    bondGram A B (N + 4) 0 j.castSucc.succ.succ =
      trace (leftTransfer A B * transfer A ^ (j : ℕ) * rightTransfer A B *
        transfer A ^ (N - j)) := by
  have h1 : finRotate (N + 4) j.castSucc.succ.succ = j.succ.succ.succ :=
    finRotate_of_lt (k := (j : ℕ) + 2) (by omega)
  rw [bondGram, finRotate_apply_zero, h1, sum_fin_cons]
  simp only [leftTransfer, Finset.sum_mul, trace_sum]
  refine sum_congr rfl fun a _ ↦ ?_
  rw [sum_fin_cons]
  refine sum_congr rfl fun b _ ↦ ?_
  simp only [bondAmp, bondProd_zero_one_cons, bondProd_succ_cons, ← Matrix.mul_assoc,
    sum_trace_mul_bondProd]

/-- The overlaps with the bond `0 → 1` on the ring of `n + 4` sites, summed over the second
bond. -/
theorem sum_bondGram_zero (n : ℕ) :
    ∑ m, bondGram A B (n + 4) 0 m =
      trace (sqTransfer A B * transfer A ^ (n + 2)) +
        2 * trace (overlapTransfer A B * transfer A ^ (n + 1)) +
        ∑ i ∈ range (n + 1), trace (leftTransfer A B * transfer A ^ i * rightTransfer A B *
          transfer A ^ (n - i)) := by
  rw [Fin.sum_univ_succ, Fin.sum_univ_succ, Fin.sum_univ_castSucc]
  have hl : (Fin.last (n + 1)).succ.succ = Fin.last (n + 3) := rfl
  have h01 : ((0 : Fin (n + 3)).succ : Fin (n + 4)) = 1 := rfl
  rw [hl, bondGram_zero_last, h01, bondGram_zero_zero, bondGram_zero_one]
  simp only [bondGram_zero_disjoint]
  rw [Fin.sum_univ_eq_sum_range (fun i ↦ trace (leftTransfer A B * transfer A ^ i *
    rightTransfer A B * transfer A ^ (n - i))) (n + 1)]
  ring

/-- A matrix with real entries maps the ring state to the real vector `∑ⱼ bondAmp`. -/
theorem ringHamiltonian_mulVec_ringMPS (hB : ∀ p q, (B p q).im = 0) (L : ℕ) :
    ringHamiltonian B L *ᵥ ringMPS A L =
      fun s ↦ ((∑ j, bondAmp A j (finRotate L j) B s : ℝ) : ℂ) := by
  have hre : ∀ (j k : Fin L) (s t : Fin L → d),
      bondOp j k B s t = ((bondOp j k B s t).re : ℂ) := by
    intro j k s t
    apply Complex.ext
    · simp
    · simp only [bondOp, of_apply, Complex.ofReal_im]
      split_ifs
      · exact hB _ _
      · rfl
  funext s
  simp only [ringHamiltonian, mulVec, dotProduct, Matrix.sum_apply, ringMPS, Finset.sum_mul,
    bondAmp_eq_sum, Complex.ofReal_sum, Complex.ofReal_mul]
  rw [sum_comm]
  refine sum_congr rfl fun j _ ↦ sum_congr rfl fun t _ ↦ ?_
  rw [← hre]

/-- `‖H ψ‖²` is the sum of all overlaps of two ring bonds. -/
theorem nsq_ringHamiltonian_mulVec_eq_sum_bondGram (hB : ∀ p q, (B p q).im = 0) (L : ℕ) :
    nsq (ringHamiltonian B L *ᵥ ringMPS A L) = ∑ j, ∑ k, bondGram A B L j k := by
  rw [ringHamiltonian_mulVec_ringMPS A B hB]
  have h : ∀ s : Fin L → d, (∑ j, bondAmp A j (finRotate L j) B s) ^ 2 =
      ∑ j, ∑ k, bondAmp A j (finRotate L j) B s * bondAmp A k (finRotate L k) B s :=
    fun s ↦ by rw [sq, Finset.sum_mul_sum]
  refine (nsq_ofReal (𝕜 := ℂ) fun s ↦ ∑ j, bondAmp A j (finRotate L j) B s).trans ?_
  simp only [h, bondGram]
  rw [sum_comm]
  exact sum_congr rfl fun j _ ↦ sum_comm

/-- **The second moment of the energy of a ring matrix-product state.** For a two-site operator
`B` with real entries and `H = ∑ⱼ B_{j,j+1}` on the ring of `n + 4` sites,

`‖H ψ‖² = (n + 4) (Tr (E₂ T ^ (n + 2)) + 2 Tr (E₃ T ^ (n + 1))
  + ∑_{i ≤ n} Tr (F T ^ i F' T ^ (n - i)))`. -/
theorem nsq_ringHamiltonian_mulVec_ringMPS (n : ℕ) (hB : ∀ p q, (B p q).im = 0) :
    nsq (ringHamiltonian B (n + 4) *ᵥ ringMPS A (n + 4)) =
      (n + 4 : ℕ) * (trace (sqTransfer A B * transfer A ^ (n + 2)) +
        2 * trace (overlapTransfer A B * transfer A ^ (n + 1)) +
        ∑ i ∈ range (n + 1), trace (leftTransfer A B * transfer A ^ i * rightTransfer A B *
          transfer A ^ (n - i))) := by
  rw [nsq_ringHamiltonian_mulVec_eq_sum_bondGram A B hB, sum_bondGram A B (n + 3),
    sum_bondGram_zero]

/-- **The three moments of a ring matrix-product state** on `n + 4` sites, for a two-site
operator with real entries: the norm, the energy and the second moment of the energy as traces
on the doubled bond space. -/
theorem ringMPS_moments (n : ℕ) (hB : ∀ p q, (B p q).im = 0) :
    nsq (ringMPS A (n + 4)) = trace (transfer A ^ (n + 4)) ∧
    qform (ringHamiltonian B (n + 4)) (ringMPS A (n + 4)) =
      (n + 4 : ℕ) * trace (twoSiteTransfer A B * transfer A ^ (n + 2)) ∧
    nsq (ringHamiltonian B (n + 4) *ᵥ ringMPS A (n + 4)) =
      (n + 4 : ℕ) * (trace (sqTransfer A B * transfer A ^ (n + 2)) +
        2 * trace (overlapTransfer A B * transfer A ^ (n + 1)) +
        ∑ i ∈ range (n + 1), trace (leftTransfer A B * transfer A ^ i * rightTransfer A B *
          transfer A ^ (n - i))) :=
  ⟨nsq_ringMPS A _, qform_ringHamiltonian_ringMPS A (n + 2) B,
    nsq_ringHamiltonian_mulVec_ringMPS A B n hB⟩

end Gram

/-! ### The spin-one Heisenberg ring in the `S^z` basis -/

namespace SpinOneHeisenberg

open CertifiedGaps.SpinOneHeisenberg

/-- The Heisenberg ring in the `S^z` basis is the ring Hamiltonian of the integer bond matrix
`exchangeZ`. -/
theorem hamiltonianZ_eq_ringHamiltonian (L : ℕ) :
    hamiltonianZ L = ringHamiltonian (exchangeZ.map (↑)) L :=
  rfl

/-- The complex cast of `exchangeZ` has real entries. -/
theorem exchangeZ_map_im (p q : Fin 3 × Fin 3) :
    ((exchangeZ.map (↑) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ) p q).im = 0 := by
  simp

variable {χ : Type*} [Fintype χ] [DecidableEq χ] (A : Fin 3 → Matrix χ χ ℝ)

/-- The three moments of a ring matrix-product state for the spin-one Heisenberg ring in the
`S^z` basis, with `E = exchangeZ` cast to `ℂ`. -/
theorem ringMPS_momentsZ (n : ℕ) :
    nsq (ringMPS A (n + 4)) = trace (transfer A ^ (n + 4)) ∧
    qform (hamiltonianZ (n + 4)) (ringMPS A (n + 4)) =
      (n + 4 : ℕ) * trace (twoSiteTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 2)) ∧
    nsq (hamiltonianZ (n + 4) *ᵥ ringMPS A (n + 4)) =
      (n + 4 : ℕ) * (trace (sqTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 2)) +
        2 * trace (overlapTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 1)) +
        ∑ i ∈ range (n + 1), trace (leftTransfer A (exchangeZ.map (↑)) * transfer A ^ i *
          rightTransfer A (exchangeZ.map (↑)) * transfer A ^ (n - i))) :=
  ringMPS_moments A _ n exchangeZ_map_im

/-- **Trial bounds from traces.** With `N = Tr (T ^ L)`, `E = L Tr (E_h T ^ (L - 2))` and `S`
the transfer-matrix second moment on `L = n + 4` sites, the inequalities `0 < N`,
`e_lo N ≤ E ≤ e_hi N` and `S N - E² ≤ V N²` between real numbers are `TrialBounds` for the ring
matrix-product state rotated to the Cartesian basis. -/
theorem trialBounds_ringMPS (n : ℕ) {e_lo e_hi V N E S : ℝ}
    (hN : N = trace (transfer A ^ (n + 4)))
    (hE : E = (n + 4 : ℕ) *
      trace (twoSiteTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 2)))
    (hS : S = (n + 4 : ℕ) * (trace (sqTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 2)) +
        2 * trace (overlapTransfer A (exchangeZ.map (↑)) * transfer A ^ (n + 1)) +
        ∑ i ∈ range (n + 1), trace (leftTransfer A (exchangeZ.map (↑)) * transfer A ^ i *
          rightTransfer A (exchangeZ.map (↑)) * transfer A ^ (n - i))))
    (pos : 0 < N) (lo : e_lo * N ≤ E) (hi : E ≤ e_hi * N) (var : S * N - E ^ 2 ≤ V * N ^ 2) :
    TrialBounds (n + 4) (szFrame (n + 4) *ᵥ ringMPS A (n + 4)) e_lo e_hi V := by
  obtain ⟨h0, h1, h2⟩ := ringMPS_momentsZ A n
  rw [← hN] at h0
  rw [← hE] at h1
  rw [← hS] at h2
  exact trialBounds_of_sz (by omega) (by rwa [h0]) (by rwa [h0, h1]) (by rwa [h0, h1])
    (by rwa [h0, h1, h2])

end SpinOneHeisenberg

end CertifiedGroundStates
