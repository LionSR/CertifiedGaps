/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.Pauli
public import CertifiedGaps.Transfer.ProductLimit
public import Leaderboard.OddSeed.Moment

/-!
# The three-leg transverse-field Ising ladder (open rungs)

`H_L = -∑_{a=1}^3 ∑_j Z_{a,j} Z_{a,j+1} - ∑_j (Z_{1,j} Z_{2,j} + Z_{2,j} Z_{3,j})`
`- g ∑_{a,j} X_{a,j}` (Pauli matrices) on a periodic ring of `L` three-spin rungs. It is a
rungs (`model g`) with cell space `Cell = Fin 2 × Fin 2 × Fin 2` (leg `1` ⊗ leg `2` ⊗ leg `3`),
bond factors `Z₁, Z₂, Z₃`, and on-site rung-plus-field term
`o = -(Z₁ Z₂ + Z₂ Z₃) - g (X₁ + X₂ + X₃)`.

For every `g ≥ 0`, the spatial transfer operator is positive semidefinite: in the first-order
Trotter slice with time step `0 ≤ τ ≤ 1/2`, the on-site factor `W = 1 - τ o` is entrywise
nonnegative and the diagonal inter-rung bond factor `∏_α (1 + τ Z_α ⊗ Z_α)` expands as a sum of
symmetric outer products. Hence `Tr (rungSlice^M) = Tr ((Aᴴ A)^L)` for every `L ≥ 1` and every
sufficiently large `M`, yielding `HasSpatialMomentBoundsAll (model g).spectrum 2` and enabling
odd seed lengths (`n₀ = 3` rungs).

## Main results

* `Leaderboard.Models.ThreeLegIsing.model`: the three-leg transverse-field Ising ladder as an
  `RPRing`.
* `Leaderboard.Models.ThreeLegIsing.hasSpatialMomentBoundsAll`: the all-lengths spatial moment
  inequalities for every `g ≥ 0`.
-/

@[expose] public section

open Matrix Real Filter
open scoped Kronecker ComplexOrder

namespace Leaderboard.Models.ThreeLegIsing

open CertifiedGaps

/-- The local state space of one three-spin rung: leg `1` ⊗ leg `2` ⊗ leg `3`. -/
abbrev Cell := Fin 2 × Fin 2 × Fin 2

/-- Pauli `Z` on leg `1` of a three-spin rung. -/
def Z₁ : Matrix Cell Cell ℝ := pauliZ ⊗ₖ (1 : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ)

/-- Pauli `Z` on leg `2` of a three-spin rung. -/
def Z₂ : Matrix Cell Cell ℝ :=
  (1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ (pauliZ ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℝ))

/-- Pauli `Z` on leg `3` of a three-spin rung. -/
def Z₃ : Matrix Cell Cell ℝ :=
  (1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ ((1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ pauliZ)

/-- Pauli `X` on leg `1` of a three-spin rung. -/
def X₁ : Matrix Cell Cell ℝ := pauliX ⊗ₖ (1 : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℝ)

/-- Pauli `X` on leg `2` of a three-spin rung. -/
def X₂ : Matrix Cell Cell ℝ :=
  (1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ (pauliX ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℝ))

/-- Pauli `X` on leg `3` of a three-spin rung. -/
def X₃ : Matrix Cell Cell ℝ :=
  (1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ ((1 : Matrix (Fin 2) (Fin 2) ℝ) ⊗ₖ pauliX)

theorem Z₁_transpose : Z₁ᵀ = Z₁ := by
  simp [Z₁, ← kroneckerMap_transpose, pauliZ_transpose]

theorem Z₂_transpose : Z₂ᵀ = Z₂ := by
  simp [Z₂, ← kroneckerMap_transpose, pauliZ_transpose]

theorem Z₃_transpose : Z₃ᵀ = Z₃ := by
  simp [Z₃, ← kroneckerMap_transpose, pauliZ_transpose]

theorem X₁_transpose : X₁ᵀ = X₁ := by
  simp [X₁, ← kroneckerMap_transpose, pauliX_transpose]

theorem X₂_transpose : X₂ᵀ = X₂ := by
  simp [X₂, ← kroneckerMap_transpose, pauliX_transpose]

theorem X₃_transpose : X₃ᵀ = X₃ := by
  simp [X₃, ← kroneckerMap_transpose, pauliX_transpose]

/-- The `±1` spin value of a single `Fin 2` coordinate (`0 ↦ +1`, `1 ↦ -1`). -/
def spinSign (s : Fin 2) : ℝ := if s = 0 then 1 else -1

/-- The `±1` spin value on leg `α` of a rung configuration `u`. -/
def legSign (α : Fin 3) (u : Cell) : ℝ :=
  match α with
  | ⟨0, _⟩ => spinSign u.1
  | ⟨1, _⟩ => spinSign u.2.1
  | ⟨2, _⟩ => spinSign u.2.2

theorem Z₁_apply (u v : Cell) : Z₁ u v = if u = v then legSign 0 u else 0 := by
  rcases u with ⟨a₁, b₁, c₁⟩; rcases v with ⟨a₂, b₂, c₂⟩
  fin_cases a₁ <;> fin_cases b₁ <;> fin_cases c₁ <;>
    fin_cases a₂ <;> fin_cases b₂ <;> fin_cases c₂ <;>
    simp [Z₁, pauliZ, legSign, spinSign, kroneckerMap_apply]

theorem Z₂_apply (u v : Cell) : Z₂ u v = if u = v then legSign 1 u else 0 := by
  rcases u with ⟨a₁, b₁, c₁⟩; rcases v with ⟨a₂, b₂, c₂⟩
  fin_cases a₁ <;> fin_cases b₁ <;> fin_cases c₁ <;>
    fin_cases a₂ <;> fin_cases b₂ <;> fin_cases c₂ <;>
    simp [Z₂, pauliZ, legSign, spinSign, kroneckerMap_apply]

theorem Z₃_apply (u v : Cell) : Z₃ u v = if u = v then legSign 2 u else 0 := by
  rcases u with ⟨a₁, b₁, c₁⟩; rcases v with ⟨a₂, b₂, c₂⟩
  fin_cases a₁ <;> fin_cases b₁ <;> fin_cases c₁ <;>
    fin_cases a₂ <;> fin_cases b₂ <;> fin_cases c₂ <;>
    simp [Z₃, pauliZ, legSign, spinSign, kroneckerMap_apply]

theorem Z₁_mul_Z₂_apply (u v : Cell) :
    (Z₁ * Z₂) u v = if u = v then legSign 0 u * legSign 1 u else 0 := by
  simp only [Matrix.mul_apply, Z₁_apply, Z₂_apply, ite_mul, zero_mul, Finset.sum_ite_eq,
    Finset.mem_univ, ↓reduceIte]
  split_ifs <;> simp

theorem Z₂_mul_Z₃_apply (u v : Cell) :
    (Z₂ * Z₃) u v = if u = v then legSign 1 u * legSign 2 u else 0 := by
  simp only [Matrix.mul_apply, Z₂_apply, Z₃_apply, ite_mul, zero_mul, Finset.sum_ite_eq,
    Finset.mem_univ, ↓reduceIte]
  split_ifs <;> simp

theorem Z₁_mul_Z₂_transpose : (Z₁ * Z₂)ᵀ = Z₁ * Z₂ := by
  ext u v
  simp only [transpose_apply, Z₁_mul_Z₂_apply]
  by_cases h : u = v <;> simp [h, eq_comm]

theorem Z₂_mul_Z₃_transpose : (Z₂ * Z₃)ᵀ = Z₂ * Z₃ := by
  ext u v
  simp only [transpose_apply, Z₂_mul_Z₃_apply]
  by_cases h : u = v <;> simp [h, eq_comm]

/-- The three-leg transverse-field Ising ladder (open three-spin rungs) at transverse field `g`,
as a reflection-positive ring of rungs. -/
noncomputable def model (g : ℝ) : RPRing Cell (Fin 3) where
  C := ![Z₁, Z₂, Z₃]
  o := -(Z₁ * Z₂ + Z₂ * Z₃) - g • (X₁ + X₂ + X₃)
  C_symm α := by
    left
    fin_cases α
    · exact Z₁_transpose
    · exact Z₂_transpose
    · exact Z₃_transpose
  o_symm := by
    simp only [transpose_sub, transpose_add, transpose_neg, transpose_smul,
      Z₁_mul_Z₂_transpose, Z₂_mul_Z₃_transpose, X₁_transpose, X₂_transpose, X₃_transpose]

/-! ### Positive spatial transfer operator for `g ≥ 0` -/

/-- The bond factor `C α` is diagonal with diagonal entries `legSign α`. -/
theorem C_apply_eq (g : ℝ) (α : Fin 3) (u v : Cell) :
    (model g).C α u v = if u = v then legSign α u else 0 := by
  fin_cases α
  · exact Z₁_apply u v
  · exact Z₂_apply u v
  · exact Z₃_apply u v

/-- The complex bond factor `Cc α` is diagonal with entries `(legSign α u : ℂ)`. -/
theorem Cc_apply_eq (g : ℝ) (α : Fin 3) (u v : Cell) :
    (model g).Cc α u v = if u = v then (legSign α u : ℂ) else 0 := by
  rw [RPRing.Cc, map_apply, C_apply_eq]
  split_ifs <;> simp

/-- The on-site Trotter factor `W = 1 - τ o` on one rung. -/
noncomputable def rungWeight (g τ : ℝ) : Matrix Cell Cell ℝ :=
  1 - τ • (model g).o

/-- For `g ≥ 0` and `0 ≤ τ ≤ 1/2`, the on-site Trotter matrix `1 - τ o` is entrywise
nonnegative. -/
theorem rungWeight_nonneg {g τ : ℝ} (hg : 0 ≤ g) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 2)
    (u v : Cell) : 0 ≤ rungWeight g τ u v := by
  rcases u with ⟨a₁, b₁, c₁⟩
  rcases v with ⟨a₂, b₂, c₂⟩
  simp only [rungWeight, model, Matrix.sub_apply, Matrix.smul_apply, Matrix.neg_apply,
    Matrix.add_apply, Z₁_mul_Z₂_apply, Z₂_mul_Z₃_apply, smul_eq_mul]
  fin_cases a₁ <;> fin_cases b₁ <;> fin_cases c₁ <;>
    fin_cases a₂ <;> fin_cases b₂ <;> fin_cases c₂ <;>
    simp [X₁, X₂, X₃, pauliX, legSign, spinSign, kroneckerMap_apply] <;>
    nlinarith

/-- The inter-rung diagonal Trotter weight `∏_α (1 + τ ζ_α(u) ζ_α(v))`. -/
def bondWeight (τ : ℝ) (u v : Cell) : ℝ :=
  ∏ α : Fin 3, (1 + τ * legSign α u * legSign α v)

/-- The list of local terms whose sum is `-(model g).hamiltonian L`. -/
noncomputable def sliceTerms (g : ℝ) (L : ℕ) :
    List (Matrix (Fin L → Cell) (Fin L → Cell) ℂ) :=
  (List.ofFn fun j : Fin L ↦ -(model g).site L j) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 0 ⊗ₖ (model g).Cc 0)) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 1 ⊗ₖ (model g).Cc 1)) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 2 ⊗ₖ (model g).Cc 2))

/-- First-order Trotter slice for `ThreeLegIsing.model g`. -/
noncomputable def rungSlice (g : ℝ) (L : ℕ) (τ : ℝ) :
    Matrix (Fin L → Cell) (Fin L → Cell) ℂ :=
  ((sliceTerms g L).map fun h ↦ 1 + (τ : ℂ) • h).prod

/-- The Trotter trace approximant `Re Tr (rungSlice g L (β/M) ^ M)`. -/
noncomputable def rungTrotterTrace (g : ℝ) (M : ℕ) (β : ℝ) (L : ℕ) : ℝ :=
  (trace (rungSlice g L (β / M) ^ M)).re

/-- The sum of `sliceTerms g L` is `-(model g).hamiltonian L`. -/
theorem sliceTerms_sum (g : ℝ) (L : ℕ) :
    (sliceTerms g L).sum = -(model g).hamiltonian L := by
  have hDc : ∀ α : Fin 3, (model g).Dc α = (model g).Cc α :=
    fun α ↦ (model g).Dc_eq_of_refl rfl α
  have hbond : ∀ j : Fin L,
      bondOp j (finRotate L j) ((model g).Cc 0 ⊗ₖ (model g).Cc 0) +
      bondOp j (finRotate L j) ((model g).Cc 1 ⊗ₖ (model g).Cc 1) +
      bondOp j (finRotate L j) ((model g).Cc 2 ⊗ₖ (model g).Cc 2) =
      -(model g).bond L j := by
    intro j
    rw [RPRing.bond, RPRing.bondMatrix, bondOp_neg, neg_neg, bondOp_sum, Fin.sum_univ_three]
    simp only [hDc]
  simp only [sliceTerms, List.sum_append, List.sum_ofFn, Finset.sum_neg_distrib]
  rw [add_assoc, add_assoc, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  have hsum : ∑ x : Fin L,
      (bondOp x (finRotate L x) ((model g).Cc 0 ⊗ₖ (model g).Cc 0) +
        (bondOp x (finRotate L x) ((model g).Cc 1 ⊗ₖ (model g).Cc 1) +
          bondOp x (finRotate L x) ((model g).Cc 2 ⊗ₖ (model g).Cc 2))) =
      -∑ j : Fin L, (model g).bond L j := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [← add_assoc, hbond j]
  rw [hsum, RPRing.hamiltonian, neg_add, add_comm]

/-- A product of `List.ofFn` diagonal matrices is diagonal with entries the product. -/
theorem list_prod_ofFn_diagonal {α R : Type*} [Fintype α] [DecidableEq α] [CommRing R] :
    ∀ {n : ℕ} (f : Fin n → α → R),
      (List.ofFn fun j ↦ diagonal (f j)).prod = diagonal (fun x ↦ ∏ j, f j x)
  | 0, f => by simp [diagonal_one]
  | n + 1, f => by
    rw [List.ofFn_succ, List.prod_cons, list_prod_ofFn_diagonal, diagonal_mul_diagonal]
    congr 1
    ext x
    rw [Fin.prod_univ_succ]

/-- `1 + τ • (-siteOp j oc) = siteOp j ((rungWeight g τ).map Complex.ofReal)`. -/
theorem one_add_smul_neg_site (g : ℝ) (L : ℕ) (τ : ℝ) (j : Fin L) :
    1 + (τ : ℂ) • (-(model g).site L j) =
      siteOp j ((rungWeight g τ).map Complex.ofReal) := by
  ext σ σ'
  simp only [RPRing.site, Matrix.add_apply, Matrix.smul_apply, Matrix.neg_apply,
    siteOp_apply, Matrix.one_apply, smul_eq_mul, rungWeight, RPRing.oc, map_apply,
    Matrix.sub_apply, Complex.ofReal_sub, Complex.ofReal_mul]
  by_cases h : ∀ i, i ≠ j → σ i = σ' i
  · rw [ite_eq_left h, ite_eq_left h]
    by_cases hj : σ j = σ' j
    · have heq : σ = σ' := funext fun i ↦ if hi : i = j then hi ▸ hj else h i hi
      simp [heq, sub_eq_add_neg]
    · have hne : σ ≠ σ' := fun heq ↦ hj (congrFun heq j)
      simp [hne, hj, sub_eq_add_neg]
  · have hne : σ ≠ σ' := fun heq ↦ h fun i _ ↦ congrFun heq i
    simp [h, hne]

/-- The on-site part of `rungSlice` is `piTensor (fun _ ↦ (rungWeight g τ).map Complex.ofReal)`. -/
theorem prod_site_factors (g : ℝ) (L : ℕ) (τ : ℝ) :
    (List.ofFn fun j : Fin L ↦ 1 + (τ : ℂ) • (-(model g).site L j)).prod =
      piTensor fun _ : Fin L ↦ (rungWeight g τ).map Complex.ofReal := by
  have h1 : (List.ofFn fun j : Fin L ↦ 1 + (τ : ℂ) • (-(model g).site L j)) =
      List.ofFn fun j : Fin L ↦
        piTensor fun i : Fin L ↦ if i = j then (rungWeight g τ).map Complex.ofReal else 1 := by
    congr 1; funext j; exact one_add_smul_neg_site g L τ j
  rw [h1, list_prod_ofFn_piTensor]
  congr 1; funext i
  exact list_prod_ofFn_ite (fun j : Fin L ↦ i = j)
    (fun _ ↦ (rungWeight g τ).map Complex.ofReal) i fun j ↦ eq_comm

/-- Each inter-rung bond factor `1 + τ • bondOp j (finRotate L j) (Cc α ⊗ₖ Cc α)` is diagonal. -/
theorem bond_factor_eq_diagonal (g : ℝ) (L : ℕ) (τ : ℝ) (α : Fin 3) (j : Fin L) :
    1 + (τ : ℂ) • bondOp j (finRotate L j) ((model g).Cc α ⊗ₖ (model g).Cc α) =
      diagonal fun σ : Fin L → Cell ↦
        ((1 + τ * legSign α (σ j) * legSign α (σ (finRotate L j)) : ℝ) : ℂ) := by
  have hdiag : ∀ p q : Cell × Cell,
      ((model g).Cc α ⊗ₖ (model g).Cc α) p q =
        if p = q then (legSign α p.1 : ℂ) * (legSign α p.2 : ℂ) else 0 := by
    intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
    simp only [kroneckerMap_apply, Cc_apply_eq, Prod.mk.injEq]
    split_ifs <;> simp_all
  ext σ σ'
  rw [Matrix.add_apply, Matrix.smul_apply,
    bondOp_diag_apply j (finRotate L j) _ _ hdiag σ σ',
    Matrix.one_apply, diagonal_apply]
  by_cases h : σ = σ'
  · subst h
    simp [mul_assoc]
  · simp [h]

/-- Exact matrix entries of `rungSlice g L τ`. -/
theorem rungSlice_apply (g : ℝ) (L : ℕ) (τ : ℝ) (σ σ' : Fin L → Cell) :
    rungSlice g L τ σ σ' =
      (∏ j : Fin L, (rungWeight g τ (σ j) (σ' j) : ℂ)) *
        (∏ j : Fin L, (bondWeight τ (σ' j) (σ' (finRotate L j)) : ℂ)) := by
  have hprod : rungSlice g L τ =
      piTensor (fun _ : Fin L ↦ (rungWeight g τ).map Complex.ofReal) *
        diagonal (fun σ : Fin L → Cell ↦
          ∏ j : Fin L, (bondWeight τ (σ j) (σ (finRotate L j)) : ℂ)) := by
    simp only [rungSlice, sliceTerms, List.map_append, List.prod_append, List.map_ofFn,
      Function.comp_def]
    rw [prod_site_factors]
    simp only [bond_factor_eq_diagonal, list_prod_ofFn_diagonal, Matrix.mul_assoc,
      diagonal_mul_diagonal]
    congr 2
    ext σ
    rw [← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun j _ ↦ ?_
    simp only [bondWeight, Fin.prod_univ_three, Complex.ofReal_mul]
  rw [hprod, mul_diagonal, piTensor_apply]
  rfl

/-- Local factor of `1 + τ ζ_α(u) ζ_α(v) = ∑_b φ_b(u) φ_b(v)` for `τ ≥ 0`. -/
noncomputable def bondLegFactor (τ : ℝ) (α : Fin 3) (b : Bool) (u : Cell) : ℝ :=
  if b then Real.sqrt τ * legSign α u else 1

/-- Expansion of `bondWeight τ u v` as a sum of products over `Fin 3 → Bool`. -/
theorem bondWeight_eq_sum {τ : ℝ} (hτ : 0 ≤ τ) (u v : Cell) :
    bondWeight τ u v =
      ∑ s : Fin 3 → Bool,
        (∏ α : Fin 3, bondLegFactor τ α (s α) u) * (∏ α : Fin 3, bondLegFactor τ α (s α) v) := by
  have hterm : ∀ α : Fin 3,
      1 + τ * legSign α u * legSign α v =
        ∑ b : Bool, bondLegFactor τ α b u * bondLegFactor τ α b v := by
    intro α
    rw [Fintype.sum_bool]
    simp only [bondLegFactor]
    simp only [↓reduceIte, Bool.false_eq_true, one_mul]
    have hsq : Real.sqrt τ * Real.sqrt τ = τ := Real.mul_self_sqrt hτ
    calc 1 + τ * legSign α u * legSign α v
        = 1 + (Real.sqrt τ * Real.sqrt τ) * legSign α u * legSign α v := by rw [hsq]
      _ = Real.sqrt τ * legSign α u * (Real.sqrt τ * legSign α v) + 1 := by ring
  calc bondWeight τ u v
      = ∏ α : Fin 3, ∑ b : Bool, bondLegFactor τ α b u * bondLegFactor τ α b v :=
        Finset.prod_congr rfl fun α _ ↦ hterm α
    _ = ∑ s : Fin 3 → Bool, ∏ α : Fin 3, bondLegFactor τ α (s α) u * bondLegFactor τ α (s α) v :=
        Fintype.prod_sum _
    _ = ∑ s : Fin 3 → Bool,
          (∏ α : Fin 3, bondLegFactor τ α (s α) u) * (∏ α : Fin 3, bondLegFactor τ α (s α) v) :=
        Finset.sum_congr rfl fun s _ ↦ Finset.prod_mul_distrib

/-- Closed-time-loop on-site weight of a rung worldline `u : Fin M → Cell`. -/
noncomputable def timeWeight (g : ℝ) (M : ℕ) (τ : ℝ) (u : Fin M → Cell) : ℝ :=
  ∏ t : Fin M, rungWeight g τ (u t) (u (finRotate M t))

theorem timeWeight_nonneg {g τ : ℝ} (hg : 0 ≤ g) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 2)
    (M : ℕ) (u : Fin M → Cell) : 0 ≤ timeWeight g M τ u :=
  Finset.prod_nonneg fun t _ ↦ rungWeight_nonneg hg hτ0 hτ1 (u t) (u (finRotate M t))

/-- Real rectangular factor `A` such that `T = Aᴴ A` is the positive semidefinite spatial
transfer matrix of the Trotterized three-leg ladder. -/
noncomputable def transferFactor (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Fin 3 → Bool) (Fin M → Cell) ℝ :=
  of fun S u ↦
    Real.sqrt (timeWeight g M τ u) * ∏ t : Fin M, ∏ α : Fin 3, bondLegFactor τ α (S t α) (u t)

/-- Complexified rectangular factor `Ac`. -/
noncomputable def transferFactorC (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Fin 3 → Bool) (Fin M → Cell) ℂ :=
  (transferFactor g M τ).map Complex.ofReal

/-- Positive semidefinite spatial transfer matrix `T = Acᴴ * Ac`. -/
noncomputable def spatialTransfer (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Cell) (Fin M → Cell) ℂ :=
  (transferFactorC g M τ)ᴴ * transferFactorC g M τ

theorem spatialTransfer_posSemidef (g : ℝ) (M : ℕ) (τ : ℝ) :
    (spatialTransfer g M τ).PosSemidef :=
  posSemidef_conjTranspose_mul_self _

/-- Explicit matrix entries of `spatialTransfer g M τ` for `τ ≥ 0`. -/
theorem spatialTransfer_apply {g τ : ℝ} (hτ : 0 ≤ τ) (M : ℕ) (u v : Fin M → Cell) :
    spatialTransfer g M τ u v =
      ((Real.sqrt (timeWeight g M τ u) * Real.sqrt (timeWeight g M τ v) *
        ∏ t : Fin M, bondWeight τ (u t) (v t) : ℝ) : ℂ) := by
  have hreal :
      ∑ S : Fin M → Fin 3 → Bool, transferFactor g M τ S u * transferFactor g M τ S v =
        Real.sqrt (timeWeight g M τ u) * Real.sqrt (timeWeight g M τ v) *
          ∏ t : Fin M, bondWeight τ (u t) (v t) := by
    have hprod :
        ∏ t : Fin M, bondWeight τ (u t) (v t) =
          ∑ S : Fin M → Fin 3 → Bool,
            (∏ t : Fin M, ∏ α : Fin 3, bondLegFactor τ α (S t α) (u t)) *
              (∏ t : Fin M, ∏ α : Fin 3, bondLegFactor τ α (S t α) (v t)) := by
      calc ∏ t : Fin M, bondWeight τ (u t) (v t)
          = ∏ t : Fin M, ∑ s : Fin 3 → Bool,
              (∏ α : Fin 3, bondLegFactor τ α (s α) (u t)) *
                (∏ α : Fin 3, bondLegFactor τ α (s α) (v t)) :=
            Finset.prod_congr rfl fun t _ ↦ bondWeight_eq_sum hτ (u t) (v t)
        _ = ∑ S : Fin M → Fin 3 → Bool, ∏ t : Fin M,
              (∏ α : Fin 3, bondLegFactor τ α (S t α) (u t)) *
                (∏ α : Fin 3, bondLegFactor τ α (S t α) (v t)) :=
            Fintype.prod_sum _
        _ = _ := Finset.sum_congr rfl fun S _ ↦ Finset.prod_mul_distrib
    rw [hprod, Finset.mul_sum]
    refine Finset.sum_congr rfl fun S _ ↦ ?_
    simp only [transferFactor, of_apply]
    ring
  rw [← hreal, spatialTransfer, Matrix.mul_apply]
  simp only [conjTranspose_apply, transferFactorC, map_apply, Complex.star_def,
    Complex.conj_ofReal, Complex.ofReal_sum, Complex.ofReal_mul]

/-- **All-lengths transfer factorization.** For `g ≥ 0`, `0 ≤ τ ≤ 1/2`, `1 ≤ M`, and every
`L ≥ 1` (odd or even), `Tr (rungSlice g L τ ^ M) = Tr (spatialTransfer g M τ ^ L)`. -/
theorem trace_rungSlice_pow_eq_trace_transfer {g τ : ℝ} (hg : 0 ≤ g) (hτ0 : 0 ≤ τ)
    (hτ1 : τ ≤ 1 / 2) {M L : ℕ} (hM : 1 ≤ M) (hL : 1 ≤ L) :
    trace (rungSlice g L τ ^ M) = trace (spatialTransfer g M τ ^ L) := by
  rw [trace_pow_eq_sum_closedPath _ hM, trace_pow_eq_sum_closedPath _ hL]
  let e : (Fin M → Fin L → Cell) ≃ (Fin L → Fin M → Cell) := Equiv.piComm _
  refine (Fintype.sum_equiv e _ (fun p ↦
    ∏ j : Fin L, spatialTransfer g M τ (p j) (p (finRotate L j))) fun q ↦ ?_)
  simp only [e, rungSlice_apply, Finset.prod_mul_distrib]
  have h1 :
      (∏ t : Fin M, ∏ j : Fin L, (rungWeight g τ (q t j) (q (finRotate M t) j) : ℂ)) =
        ∏ j : Fin L, (timeWeight g M τ (fun t ↦ q t j) : ℂ) := by
    rw [Finset.prod_comm]
    refine Finset.prod_congr rfl fun j _ ↦ ?_
    simp [timeWeight, Complex.ofReal_prod]
  have h2 :
      (∏ t : Fin M, ∏ j : Fin L,
        (bondWeight τ (q (finRotate M t) j) (q (finRotate M t) (finRotate L j)) : ℂ)) =
        ∏ j : Fin L, ∏ t : Fin M,
          (bondWeight τ (q t j) (q t (finRotate L j)) : ℂ) := by
    rw [Finset.prod_comm]
    refine Finset.prod_congr rfl fun j _ ↦ ?_
    exact Equiv.prod_comp (finRotate M) fun t ↦
      (bondWeight τ (q t j) (q t (finRotate L j)) : ℂ)
  rw [h1, h2]
  have hrhs :
      (∏ j : Fin L,
        spatialTransfer g M τ (fun t ↦ q t j) (fun t ↦ q t (finRotate L j))) =
      (∏ j : Fin L, (timeWeight g M τ (fun t ↦ q t j) : ℂ)) *
        (∏ j : Fin L, ∏ t : Fin M, (bondWeight τ (q t j) (q t (finRotate L j)) : ℂ)) := by
    simp only [spatialTransfer_apply hτ0, Complex.ofReal_mul, Complex.ofReal_prod,
      Finset.prod_mul_distrib]
    congr 1
    have hrot :
        (∏ j : Fin L, (Real.sqrt (timeWeight g M τ (fun t ↦ q t (finRotate L j))) : ℂ)) =
          ∏ j : Fin L, (Real.sqrt (timeWeight g M τ (fun t ↦ q t j)) : ℂ) :=
      Equiv.prod_comp (finRotate L) fun j ↦
        (Real.sqrt (timeWeight g M τ (fun t ↦ q t j)) : ℂ)
    rw [hrot, ← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun j _ ↦ ?_
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (timeWeight_nonneg hg hτ0 hτ1 M _)]
  exact hrhs.symm

/-- Each Trotter approximant with `M ≥ 1` and `β / M ≤ 1/2` has the all-lengths moment form from
`L = 1` on. -/
theorem hasMomentFormAll_rungTrotter {g β : ℝ} (hg : 0 ≤ g) (hβ : 0 < β) {M : ℕ}
    (hM : 1 ≤ M) (hτ1 : β / M ≤ 1 / 2) :
    HasMomentFormAll (fun L ↦ rungTrotterTrace g M β L) 1 := by
  have hτ0 : 0 ≤ β / M := by positivity
  exact hasMomentFormAll_of_trace_pow (spatialTransfer_posSemidef g M (β / M)) fun L hL ↦ by
    rw [rungTrotterTrace, trace_rungSlice_pow_eq_trace_transfer hg hτ0 hτ1 hM hL]

/-- The Trotter traces converge to the partition function of `model g` at every length `L`. -/
theorem tendsto_rungTrotterTrace (g β : ℝ) (L : ℕ) :
    Tendsto (fun M : ℕ ↦ rungTrotterTrace g M β L) atTop
      (nhds ((model g).partitionFunction L β)) := by
  have h := tendsto_list_prod_one_add_smul_pow (sliceTerms g L) β
  rw [sliceTerms_sum, smul_neg, ← neg_smul] at h
  have hc : Continuous fun A : Matrix (Fin L → Cell) (Fin L → Cell) ℂ ↦ (trace A).re :=
    Complex.continuous_re.comp (continuous_id.matrix_trace)
  have hcomp := (hc.tendsto _).comp h
  simpa [Function.comp_def, rungTrotterTrace, rungSlice, RPRing.partitionFunction] using hcomp

/-- **The three-leg transverse-field Ising ladder has the all-lengths moment inequalities** for
every `g ≥ 0` (its spatial transfer operator is positive semidefinite), so the spacetime bootstrap
applies at odd seed lengths such as `n₀ = 3` rungs. -/
theorem hasSpatialMomentBoundsAll {g : ℝ} (hg : 0 ≤ g) :
    HasSpatialMomentBoundsAll (model g).spectrum 2 := by
  intro β hβ
  have hev : ∀ᶠ M : ℕ in atTop, HasMomentFormAll (fun L ↦ rungTrotterTrace g M β L) 1 := by
    filter_upwards [eventually_ge_atTop (Nat.ceil (2 * β) + 1)] with M hM
    have hM1 : 1 ≤ M := by omega
    have hMpos : (0 : ℝ) < M := by exact_mod_cast hM1
    have h2β : 2 * β ≤ (M : ℝ) := by
      have hceil : 2 * β ≤ (Nat.ceil (2 * β) : ℝ) := Nat.le_ceil (2 * β)
      have hle : (Nat.ceil (2 * β) : ℝ) ≤ (M : ℝ) := by
        exact_mod_cast (show Nat.ceil (2 * β) ≤ M by omega)
      linarith
    have hτ1 : β / (M : ℝ) ≤ 1 / 2 := by
      rw [div_le_iff₀ hMpos]
      linarith
    exact hasMomentFormAll_rungTrotter hg hβ hM1 hτ1
  have h1 : SpatialMomentBoundsAll (fun L ↦ (model g).partitionFunction L β) 1 :=
    SpatialMomentBoundsAll.of_tendsto_hasMomentFormAll one_pos hev fun L _ ↦
      tendsto_rungTrotterTrace g β L
  have h2 := h1.mono (by omega : 1 ≤ 2)
  simpa only [RPRing.partitionFunction_eq_sum, CertifiedGaps.partitionFunction] using h2

end Leaderboard.Models.ThreeLegIsing
