/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Transfer.ProductLimit
public import Leaderboard.OddSeed.Moment

/-!
# The two-leg 3-state quantum Potts ladder

`H_L(g) = -∑ⱼ ∑_{m=1}^2 (Z_{j,m} Z_{j+1,m}† + h.c.) - ∑ⱼ (Z_{j,1} Z_{j,2}† + h.c.)`
`- g ∑ⱼ (X_{j,1} + X_{j,1}† + X_{j,2} + X_{j,2}†)` on a periodic ring of `L` two-qutrit rungs
(`Cell = Fin 3 × Fin 3`, `g > 0`).

In the physical computational basis with trivial internal reflection `F = 1`, exact reflection
positivity holds with no basis change via four diagonal factors:
`√2 (C₁ ⊗ 1)`, `√6 (C₂ ⊗ 1)`, `√2 (1 ⊗ C₁)`, `√6 (1 ⊗ C₂)` where `C₁ = diag(1, -1/2, -1/2)` and
`C₂ = diag(0, 1/2, -1/2)`.

For every `g ≥ 0` and `0 ≤ τ ≤ 1/2`, the on-site Trotter factor `W = 1 - τ o` is entrywise
nonnegative (diagonal entries are `1 + 2τ` or `1 - τ ≥ 1/2`, off-diagonal entries are `0` or
`τ g ≥ 0`), and the diagonal inter-rung bond factor `∏_α (1 + τ f_α(u) f_α(v))` expands as a
sum of symmetric outer products. Hence `Tr (rungSlice^M) = Tr ((Aᴴ A)^L)` for every `L ≥ 1` and
every sufficiently large `M`, yielding `HasSpatialMomentBoundsAll (model g).spectrum 2` and
validating odd seed lengths (`n₀ = 3` rungs).
-/

@[expose] public section

open Matrix Real Filter
open scoped Kronecker ComplexOrder

namespace Leaderboard.Models.TwoLegPotts3

open CertifiedGaps

/-- The local state space of one two-qutrit rung: leg `1` × leg `2`. -/
abbrev Cell := Fin 3 × Fin 3

/-- Diagonal entries of `C₁ = diag(1, -1/2, -1/2)`. -/
noncomputable def c1Val : Fin 3 → ℝ := ![1, -1 / 2, -1 / 2]

/-- Diagonal entries of `C₂ = diag(0, 1/2, -1/2)`. -/
noncomputable def c2Val : Fin 3 → ℝ := ![0, 1 / 2, -1 / 2]

/-- Diagonal entries of the four reflection-positivity factors on a rung. -/
noncomputable def legFactor (α : Fin 4) (u : Cell) : ℝ :=
  match α with
  | ⟨0, _⟩ => Real.sqrt 2 * c1Val u.1
  | ⟨1, _⟩ => Real.sqrt 6 * c2Val u.1
  | ⟨2, _⟩ => Real.sqrt 2 * c1Val u.2
  | ⟨3, _⟩ => Real.sqrt 6 * c2Val u.2

/-- Intra-rung Potts interaction `-(Z₁ Z₂† + Z₁† Z₂) = -(3 δ_{u₁,u₂} - 1)`. -/
def rungZ : Matrix Cell Cell ℝ :=
  diagonal fun u ↦ if u.1 = u.2 then -2 else 1

/-- Intra-rung transverse flip operator `(X₁ + X₁†) + (X₂ + X₂†)`. -/
def rungX : Matrix Cell Cell ℝ :=
  of fun u v ↦
    (if u.1 ≠ v.1 ∧ u.2 = v.2 then 1 else 0) + (if u.1 = v.1 ∧ u.2 ≠ v.2 then 1 else 0)

theorem rungX_transpose : rungXᵀ = rungX := by
  ext u v
  simp only [transpose_apply, rungX, of_apply]
  by_cases h1 : u.1 = v.1 <;> by_cases h2 : u.2 = v.2 <;>
    simp [h1, h2, Ne.symm, eq_comm]

/-- The two-leg 3-state quantum Potts ladder at transverse field `g`, directly in the physical
computational basis. -/
noncomputable def model (g : ℝ) : RPRing Cell (Fin 4) where
  C α := diagonal (legFactor α)
  o := rungZ - g • rungX
  C_symm α := .inl (diagonal_transpose _)
  o_symm := by rw [transpose_sub, transpose_smul, rungZ, diagonal_transpose, rungX_transpose]

/-- Physical inter-rung Potts bond `-(3 δ_{u₁,v₁} - 1) - (3 δ_{u₂,v₂} - 1)`. -/
def physicalBond : Matrix (Cell × Cell) (Cell × Cell) ℂ :=
  diagonal fun p ↦
    (if p.1.1 = p.2.1 then (-2 : ℂ) else 1) + (if p.1.2 = p.2.2 then (-2 : ℂ) else 1)

theorem potts_pair_id (a b : Fin 3) :
    -((Real.sqrt 2 * c1Val a : ℂ) * (Real.sqrt 2 * c1Val b : ℂ) +
      (Real.sqrt 6 * c2Val a : ℂ) * (Real.sqrt 6 * c2Val b : ℂ)) =
      if a = b then (-2 : ℂ) else 1 := by
  have h2c : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by
    exact_mod_cast Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  have h6c : ((Real.sqrt 6 : ℝ) : ℂ) ^ 2 = 6 := by
    exact_mod_cast Real.sq_sqrt (show (0 : ℝ) ≤ 6 by norm_num)
  fin_cases a <;> fin_cases b <;>
    (simp [c1Val, c2Val]; ring_nf; norm_num [h2c, h6c])

/-- The bond term `-∑_α Cc α ⊗ Dc α` equals the physical inter-rung Potts interaction. -/
theorem bond_eq (g : ℝ) :
    -∑ α : Fin 4, (model g).Cc α ⊗ₖ (model g).Dc α = physicalBond := by
  have hD : ∀ α : Fin 4, (model g).Dc α = (model g).Cc α :=
    fun α ↦ (model g).Dc_eq_of_refl rfl α
  simp_rw [hD]
  ext ⟨u, v⟩ ⟨u', v'⟩
  simp only [Fin.sum_univ_four, Matrix.neg_apply, Matrix.add_apply, kroneckerMap_apply,
    RPRing.Cc, model, Matrix.map_apply, diagonal_apply, physicalBond, Prod.mk.injEq]
  by_cases hu : u = u'
  · subst hu
    by_cases hv : v = v'
    · subst hv
      simp only [↓reduceIte, and_self, legFactor, Complex.ofReal_mul]
      have h1 := potts_pair_id u.1 v.1
      have h2 := potts_pair_id u.2 v.2
      linear_combination h1 + h2
    · simp [hv]
  · simp [hu]

/-! ### Positive spatial transfer operator for `g ≥ 0` -/

theorem Cc_apply_eq (g : ℝ) (α : Fin 4) (u v : Cell) :
    (model g).Cc α u v = if u = v then (legFactor α u : ℂ) else 0 := by
  rw [RPRing.Cc, map_apply]
  change ((diagonal (legFactor α) u v : ℝ) : ℂ) = _
  rw [diagonal_apply]
  split_ifs <;> simp

/-- The on-site Trotter factor `W = 1 - τ o` on one rung. -/
noncomputable def rungWeight (g τ : ℝ) : Matrix Cell Cell ℝ :=
  1 - τ • (model g).o

/-- For `g ≥ 0` and `0 ≤ τ ≤ 1/2`, the on-site Trotter matrix `1 - τ o` is entrywise
nonnegative. -/
theorem rungWeight_nonneg {g τ : ℝ} (hg : 0 ≤ g) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 2)
    (u v : Cell) : 0 ≤ rungWeight g τ u v := by
  simp only [rungWeight, model, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply,
    rungZ, diagonal_apply, rungX, of_apply]
  by_cases h1 : u.1 = v.1 <;> by_cases h2 : u.2 = v.2
  · have huv : u = v := Prod.ext h1 h2
    subst huv
    by_cases heq : u.1 = u.2
    · simp [heq]; linarith
    · simp [heq]; linarith
  · have huv : u ≠ v := fun h ↦ h2 (congrArg Prod.snd h)
    simp [huv, h1, h2]; exact mul_nonneg hτ0 hg
  · have huv : u ≠ v := fun h ↦ h1 (congrArg Prod.fst h)
    simp [huv, h1, h2]; exact mul_nonneg hτ0 hg
  · have huv : u ≠ v := fun h ↦ h1 (congrArg Prod.fst h)
    simp [huv, h1, h2]

/-- The inter-rung diagonal Trotter weight `∏_α (1 + τ f_α(u) f_α(v))`. -/
noncomputable def bondWeight (τ : ℝ) (u v : Cell) : ℝ :=
  ∏ α : Fin 4, (1 + τ * legFactor α u * legFactor α v)

/-- The list of local terms whose sum is `-(model g).hamiltonian L`. -/
noncomputable def sliceTerms (g : ℝ) (L : ℕ) :
    List (Matrix (Fin L → Cell) (Fin L → Cell) ℂ) :=
  (List.ofFn fun j : Fin L ↦ -(model g).site L j) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 0 ⊗ₖ (model g).Cc 0)) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 1 ⊗ₖ (model g).Cc 1)) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 2 ⊗ₖ (model g).Cc 2)) ++
    (List.ofFn fun j : Fin L ↦
      bondOp j (finRotate L j) ((model g).Cc 3 ⊗ₖ (model g).Cc 3))

/-- First-order Trotter slice for `TwoLegPotts3.model g`. -/
noncomputable def rungSlice (g : ℝ) (L : ℕ) (τ : ℝ) :
    Matrix (Fin L → Cell) (Fin L → Cell) ℂ :=
  ((sliceTerms g L).map fun h ↦ 1 + (τ : ℂ) • h).prod

/-- The Trotter trace approximant `Re Tr (rungSlice g L (β/M) ^ M)`. -/
noncomputable def rungTrotterTrace (g : ℝ) (M : ℕ) (β : ℝ) (L : ℕ) : ℝ :=
  (trace (rungSlice g L (β / M) ^ M)).re

/-- The sum of `sliceTerms g L` is `-(model g).hamiltonian L`. -/
theorem sliceTerms_sum (g : ℝ) (L : ℕ) :
    (sliceTerms g L).sum = -(model g).hamiltonian L := by
  have hDc : ∀ α : Fin 4, (model g).Dc α = (model g).Cc α :=
    fun α ↦ (model g).Dc_eq_of_refl rfl α
  have hbond : ∀ j : Fin L,
      bondOp j (finRotate L j) ((model g).Cc 0 ⊗ₖ (model g).Cc 0) +
      bondOp j (finRotate L j) ((model g).Cc 1 ⊗ₖ (model g).Cc 1) +
      bondOp j (finRotate L j) ((model g).Cc 2 ⊗ₖ (model g).Cc 2) +
      bondOp j (finRotate L j) ((model g).Cc 3 ⊗ₖ (model g).Cc 3) =
      -(model g).bond L j := by
    intro j
    rw [RPRing.bond, RPRing.bondMatrix, bondOp_neg, neg_neg, bondOp_sum, Fin.sum_univ_four]
    simp only [hDc]
  simp only [sliceTerms, List.sum_append, List.sum_ofFn, Finset.sum_neg_distrib]
  rw [add_assoc, add_assoc, add_assoc, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib,
    ← Finset.sum_add_distrib]
  have hsum : ∑ x : Fin L,
      (bondOp x (finRotate L x) ((model g).Cc 0 ⊗ₖ (model g).Cc 0) +
        (bondOp x (finRotate L x) ((model g).Cc 1 ⊗ₖ (model g).Cc 1) +
          (bondOp x (finRotate L x) ((model g).Cc 2 ⊗ₖ (model g).Cc 2) +
            bondOp x (finRotate L x) ((model g).Cc 3 ⊗ₖ (model g).Cc 3)))) =
      -∑ j : Fin L, (model g).bond L j := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun j _ ↦ ?_
    rw [← add_assoc, ← add_assoc, hbond j]
  rw [hsum, RPRing.hamiltonian, neg_add, add_comm]

theorem list_prod_ofFn_diagonal {α R : Type*} [Fintype α] [DecidableEq α] [CommRing R] :
    ∀ {n : ℕ} (f : Fin n → α → R),
      (List.ofFn fun j ↦ diagonal (f j)).prod = diagonal (fun x ↦ ∏ j, f j x)
  | 0, f => by simp [diagonal_one]
  | n + 1, f => by
    rw [List.ofFn_succ, List.prod_cons, list_prod_ofFn_diagonal, diagonal_mul_diagonal]
    congr 1
    ext x
    rw [Fin.prod_univ_succ]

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

theorem bond_factor_eq_diagonal (g : ℝ) (L : ℕ) (τ : ℝ) (α : Fin 4) (j : Fin L) :
    1 + (τ : ℂ) • bondOp j (finRotate L j) ((model g).Cc α ⊗ₖ (model g).Cc α) =
      diagonal fun σ : Fin L → Cell ↦
        ((1 + τ * legFactor α (σ j) * legFactor α (σ (finRotate L j)) : ℝ) : ℂ) := by
  have hdiag : ∀ p q : Cell × Cell,
      ((model g).Cc α ⊗ₖ (model g).Cc α) p q =
        if p = q then (legFactor α p.1 : ℂ) * (legFactor α p.2 : ℂ) else 0 := by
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
    rw [← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun j _ ↦ ?_
    simp only [bondWeight, Fin.prod_univ_four, Complex.ofReal_mul]
  rw [hprod, mul_diagonal, piTensor_apply]
  rfl

noncomputable def bondLegFactor (τ : ℝ) (α : Fin 4) (b : Bool) (u : Cell) : ℝ :=
  if b then Real.sqrt τ * legFactor α u else 1

theorem bondWeight_eq_sum {τ : ℝ} (hτ : 0 ≤ τ) (u v : Cell) :
    bondWeight τ u v =
      ∑ s : Fin 4 → Bool,
        (∏ α : Fin 4, bondLegFactor τ α (s α) u) * (∏ α : Fin 4, bondLegFactor τ α (s α) v) := by
  have hterm : ∀ α : Fin 4,
      1 + τ * legFactor α u * legFactor α v =
        ∑ b : Bool, bondLegFactor τ α b u * bondLegFactor τ α b v := by
    intro α
    rw [Fintype.sum_bool]
    simp only [bondLegFactor, ↓reduceIte, Bool.false_eq_true, one_mul]
    have hsq : Real.sqrt τ * Real.sqrt τ = τ := Real.mul_self_sqrt hτ
    calc 1 + τ * legFactor α u * legFactor α v
        = 1 + (Real.sqrt τ * Real.sqrt τ) * legFactor α u * legFactor α v := by rw [hsq]
      _ = Real.sqrt τ * legFactor α u * (Real.sqrt τ * legFactor α v) + 1 := by ring
  calc bondWeight τ u v
      = ∏ α : Fin 4, ∑ b : Bool, bondLegFactor τ α b u * bondLegFactor τ α b v :=
        Finset.prod_congr rfl fun α _ ↦ hterm α
    _ = ∑ s : Fin 4 → Bool,
          ∏ α : Fin 4, bondLegFactor τ α (s α) u * bondLegFactor τ α (s α) v :=
        Fintype.prod_sum _
    _ = ∑ s : Fin 4 → Bool,
          (∏ α : Fin 4, bondLegFactor τ α (s α) u) * (∏ α : Fin 4, bondLegFactor τ α (s α) v) :=
        Finset.sum_congr rfl fun s _ ↦ Finset.prod_mul_distrib

noncomputable def timeWeight (g : ℝ) (M : ℕ) (τ : ℝ) (u : Fin M → Cell) : ℝ :=
  ∏ t : Fin M, rungWeight g τ (u t) (u (finRotate M t))

theorem timeWeight_nonneg {g τ : ℝ} (hg : 0 ≤ g) (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1 / 2)
    (M : ℕ) (u : Fin M → Cell) : 0 ≤ timeWeight g M τ u :=
  Finset.prod_nonneg fun t _ ↦ rungWeight_nonneg hg hτ0 hτ1 (u t) (u (finRotate M t))

noncomputable def transferFactor (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Fin 4 → Bool) (Fin M → Cell) ℝ :=
  of fun S u ↦
    Real.sqrt (timeWeight g M τ u) * ∏ t : Fin M, ∏ α : Fin 4, bondLegFactor τ α (S t α) (u t)

noncomputable def transferFactorC (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Fin 4 → Bool) (Fin M → Cell) ℂ :=
  (transferFactor g M τ).map Complex.ofReal

noncomputable def spatialTransfer (g : ℝ) (M : ℕ) (τ : ℝ) :
    Matrix (Fin M → Cell) (Fin M → Cell) ℂ :=
  (transferFactorC g M τ)ᴴ * transferFactorC g M τ

theorem spatialTransfer_posSemidef (g : ℝ) (M : ℕ) (τ : ℝ) :
    (spatialTransfer g M τ).PosSemidef :=
  posSemidef_conjTranspose_mul_self _

theorem spatialTransfer_apply {g τ : ℝ} (hτ : 0 ≤ τ) (M : ℕ) (u v : Fin M → Cell) :
    spatialTransfer g M τ u v =
      ((Real.sqrt (timeWeight g M τ u) * Real.sqrt (timeWeight g M τ v) *
        ∏ t : Fin M, bondWeight τ (u t) (v t) : ℝ) : ℂ) := by
  have hreal :
      ∑ S : Fin M → Fin 4 → Bool, transferFactor g M τ S u * transferFactor g M τ S v =
        Real.sqrt (timeWeight g M τ u) * Real.sqrt (timeWeight g M τ v) *
          ∏ t : Fin M, bondWeight τ (u t) (v t) := by
    have hprod :
        ∏ t : Fin M, bondWeight τ (u t) (v t) =
          ∑ S : Fin M → Fin 4 → Bool,
            (∏ t : Fin M, ∏ α : Fin 4, bondLegFactor τ α (S t α) (u t)) *
              (∏ t : Fin M, ∏ α : Fin 4, bondLegFactor τ α (S t α) (v t)) := by
      calc ∏ t : Fin M, bondWeight τ (u t) (v t)
          = ∏ t : Fin M, ∑ s : Fin 4 → Bool,
              (∏ α : Fin 4, bondLegFactor τ α (s α) (u t)) *
                (∏ α : Fin 4, bondLegFactor τ α (s α) (v t)) :=
            Finset.prod_congr rfl fun t _ ↦ bondWeight_eq_sum hτ (u t) (v t)
        _ = ∑ S : Fin M → Fin 4 → Bool, ∏ t : Fin M,
              (∏ α : Fin 4, bondLegFactor τ α (S t α) (u t)) *
                (∏ α : Fin 4, bondLegFactor τ α (S t α) (v t)) :=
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

theorem hasMomentFormAll_rungTrotter {g β : ℝ} (hg : 0 ≤ g) (hβ : 0 < β) {M : ℕ}
    (hM : 1 ≤ M) (hτ1 : β / M ≤ 1 / 2) :
    HasMomentFormAll (fun L ↦ rungTrotterTrace g M β L) 1 := by
  have hτ0 : 0 ≤ β / M := by positivity
  exact hasMomentFormAll_of_trace_pow (spatialTransfer_posSemidef g M (β / M)) fun L hL ↦ by
    rw [rungTrotterTrace, trace_rungSlice_pow_eq_trace_transfer hg hτ0 hτ1 hM hL]

theorem tendsto_rungTrotterTrace (g β : ℝ) (L : ℕ) :
    Tendsto (fun M : ℕ ↦ rungTrotterTrace g M β L) atTop
      (nhds ((model g).partitionFunction L β)) := by
  have h := tendsto_list_prod_one_add_smul_pow (sliceTerms g L) β
  rw [sliceTerms_sum, smul_neg, ← neg_smul] at h
  have hc : Continuous fun A : Matrix (Fin L → Cell) (Fin L → Cell) ℂ ↦ (trace A).re :=
    Complex.continuous_re.comp (continuous_id.matrix_trace)
  have hcomp := (hc.tendsto _).comp h
  simpa [Function.comp_def, rungTrotterTrace, rungSlice, RPRing.partitionFunction] using hcomp

/-- **The two-leg 3-state quantum Potts ladder has the all-lengths moment inequalities** for
every `g ≥ 0` (its spatial transfer operator is positive semidefinite), validating odd seed
lengths such as `n₀ = 3` rungs. -/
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

end Leaderboard.Models.TwoLegPotts3
