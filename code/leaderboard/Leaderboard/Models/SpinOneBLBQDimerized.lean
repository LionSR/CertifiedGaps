/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.SpinOne
public import CertifiedGaps.Local.CellSwap

/-!
# The dimerized spin-one bilinear-biquadratic (BLBQ) chain

The periodic dimerized spin-one BLBQ chain on `L` two-spin cells (`Fin 3 × Fin 3`, `N = 2L`
spins) with biquadratic ratio `lam ≥ 0` and dimerization `0 ≤ δ ≤ 1`:

`H_L = ∑ⱼ [ (1 + δ) h_BLBQ(2j-1, 2j; lam) + (1 - δ) h_BLBQ(2j, 2j+1; lam) ]`,

where `h_BLBQ(a, b; lam) = S_a · S_b - lam (S_a · S_b)²`.

In the real Cartesian basis `{|x⟩, |y⟩, |z⟩}` (`G_α = i S^α`, `SpinOne.G`), the exact 10-factor
identity with zero shift and internal cell reflection `refl = cellSwap` holds for all `0 ≤ lam`
and `δ ≤ 1`:

`-h_BLBQ(lam) = (1 + lam/2) ∑_α G_α ⊗ G_α + lam ∑_a E_aa ⊗ E_aa`
`               + (lam/2) ∑_{a<b} (E_ab + E_ba) ⊗ (E_ab + E_ba) + lam 1 ⊗ 1`.

Both the intra-cell term `oc` (`oc_eq`) and the inter-cell bond `bondMatrix` (`bondMatrix_eq`) are
identified directly with the unshifted Cartesian BLBQ interaction, with zero frame change.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneBLBQDimerized

open CertifiedGaps SpinOne

/-- Elementary symmetric basis matrices `E_aa` and `E_ab + E_ba` in the 3D Cartesian basis. -/
def diagE (a : Fin 3) : Matrix (Fin 3) (Fin 3) ℝ :=
  of fun i j ↦ if i = a ∧ j = a then 1 else 0

def symE (a b : Fin 3) : Matrix (Fin 3) (Fin 3) ℝ :=
  of fun i j ↦ if (i = a ∧ j = b) ∨ (i = b ∧ j = a) then 1 else 0

private theorem diagE_transpose (a : Fin 3) : (diagE a)ᵀ = diagE a := by
  ext i j; simp [diagE, and_comm]

private theorem symE_transpose (a b : Fin 3) : (symE a b)ᵀ = symE a b := by
  ext i j; simp [symE, or_comm, and_comm]

/-- The 10 real symmetric/antisymmetric single-site BLBQ factors weighted by `√w`. -/
noncomputable def siteFactor (lam : ℝ) : Fin 10 → Matrix (Fin 3) (Fin 3) ℝ :=
  ![Real.sqrt (1 + lam / 2) • G 0,
    Real.sqrt (1 + lam / 2) • G 1,
    Real.sqrt (1 + lam / 2) • G 2,
    Real.sqrt lam • diagE 0,
    Real.sqrt lam • diagE 1,
    Real.sqrt lam • diagE 2,
    Real.sqrt (lam / 2) • symE 0 1,
    Real.sqrt (lam / 2) • symE 0 2,
    Real.sqrt (lam / 2) • symE 1 2,
    Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)]

theorem siteFactor_symm (lam : ℝ) (α : Fin 10) :
    (siteFactor lam α)ᵀ = siteFactor lam α ∨ (siteFactor lam α)ᵀ = -siteFactor lam α := by
  fin_cases α
  · right; simp [siteFactor, transpose_smul, G_transpose]
  · right; simp [siteFactor, transpose_smul, G_transpose]
  · right; simp [siteFactor, transpose_smul, G_transpose]
  · left; simp [siteFactor, transpose_smul, diagE_transpose]
  · left; simp [siteFactor, transpose_smul, diagE_transpose]
  · left; simp [siteFactor, transpose_smul, diagE_transpose]
  · left; simp [siteFactor, transpose_smul, symE_transpose]
  · left; simp [siteFactor, transpose_smul, symE_transpose]
  · left; simp [siteFactor, transpose_smul, symE_transpose]
  · left; simp [siteFactor, transpose_smul]

/-- The dimerized spin-one BLBQ chain `(lam, δ)` as a reflection-positive ring of strong two-spin
cells in the Cartesian basis (`refl = cellSwap`, valid for `0 ≤ lam` and `δ ≤ 1`). -/
noncomputable def model (lam δ : ℝ) : RPRing (Fin 3 × Fin 3) (Fin 10) where
  C α := Real.sqrt (1 - δ) • (1 ⊗ₖ siteFactor lam α)
  o := -(1 + δ) • ∑ α : Fin 10, siteFactor lam α ⊗ₖ siteFactor lam α
  C_symm α := transpose_smul_eq_or _
    (transpose_kronecker_eq_or (.inl transpose_one) (siteFactor_symm lam α))
  o_symm := by
    rw [transpose_smul, transpose_sum_kronecker_self (siteFactor lam) (siteFactor_symm lam)]
  refl := cellSwap
  refl_symm := cellSwap_transpose
  refl_sq := cellSwap_mul_cellSwap
  refl_o := cellSwap_conj_smul_sum_kronecker_self _ _

/-! ### Exact Cartesian identification of `S₁ · S₂ - lam (S₁ · S₂)²` -/

noncomputable def Gc (α : Fin 3) : Matrix (Fin 3) (Fin 3) ℂ := (G α).map Complex.ofReal

/-- The complex spin-1 exchange matrix `S₁ · S₂ = -∑_α G_α ⊗ G_α`. -/
noncomputable def exchangeC : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  -∑ α : Fin 3, Gc α ⊗ₖ Gc α

private def swap9C : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  of fun x y ↦ if x.1 = y.2 ∧ x.2 = y.1 then 1 else 0

private def K9C : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  of fun x y ↦ if x.1 = x.2 ∧ y.1 = y.2 then 1 else 0

private theorem exchangeC_eq : exchangeC = swap9C - K9C := by
  ext ⟨a, b⟩ ⟨c, d⟩
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
    simp [exchangeC, swap9C, K9C, Gc, G, SpinOne.leviCivita, Fin.sum_univ_three,
      kroneckerMap_apply]

private theorem exchangeC_sq_eq : exchangeC * exchangeC = 1 + K9C := by
  rw [exchangeC_eq]
  have hSS : swap9C * swap9C = 1 := by
    ext ⟨a, b⟩ ⟨c, d⟩
    simp only [Matrix.mul_apply, swap9C, of_apply, Fintype.sum_prod_type, Matrix.one_apply,
      Prod.mk.injEq,
      ite_mul, one_mul, zero_mul]
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
      simp [Fin.sum_univ_three]
  have hSK : swap9C * K9C = K9C := by
    ext ⟨a, b⟩ ⟨c, d⟩
    simp only [Matrix.mul_apply, swap9C, K9C, of_apply, Fintype.sum_prod_type,
      ite_mul, one_mul, zero_mul]
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
      simp [Fin.sum_univ_three]
  have hKS : K9C * swap9C = K9C := by
    ext ⟨a, b⟩ ⟨c, d⟩
    simp only [Matrix.mul_apply, swap9C, K9C, of_apply, Fintype.sum_prod_type,
      ite_mul, one_mul, zero_mul]
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;> simp
  have hKK : K9C * K9C = (3 : ℂ) • K9C := by
    ext ⟨a, b⟩ ⟨c, d⟩
    simp only [Matrix.mul_apply, K9C, of_apply, Fintype.sum_prod_type, Matrix.smul_apply,
      smul_eq_mul,
      ite_mul, one_mul, zero_mul]
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;> simp
  rw [sub_mul, mul_sub, mul_sub, hSS, hSK, hKS, hKK]
  ext ⟨a, b⟩ ⟨c, d⟩
  simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
  ring

private theorem sum_fin10 {M : Type*} [AddCommMonoid M] (f : Fin 10 → M) :
    ∑ i : Fin 10, f i =
      f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 + f 8 + f 9 := by
  simp only [Fin.sum_univ_castSucc, Fin.sum_univ_zero, zero_add]
  rfl

private theorem sum_siteFactor_kronecker {lam : ℝ} (hlam : 0 ≤ lam) :
    (∑ α : Fin 10, siteFactor lam α ⊗ₖ siteFactor lam α).map Complex.ofReal =
      -(exchangeC - (lam : ℂ) • (exchangeC * exchangeC)) := by
  have hsqG : ((Real.sqrt (1 + lam / 2) : ℝ) : ℂ) * ((Real.sqrt (1 + lam / 2) : ℝ) : ℂ) =
      ((1 + lam / 2 : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  have hsqL : ((Real.sqrt lam : ℝ) : ℂ) * ((Real.sqrt lam : ℝ) : ℂ) = (lam : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt hlam]
  have hsqH : ((Real.sqrt (lam / 2) : ℝ) : ℂ) * ((Real.sqrt (lam / 2) : ℝ) : ℂ) =
      ((lam / 2 : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  have hG : (∑ α : Fin 3, Gc α ⊗ₖ Gc α) = K9C - swap9C := by
    rw [← neg_neg (∑ α : Fin 3, Gc α ⊗ₖ Gc α), ← exchangeC, exchangeC_eq]; abel
  have hSym :
      (diagE 0).map Complex.ofReal ⊗ₖ (diagE 0).map Complex.ofReal
      + (diagE 1).map Complex.ofReal ⊗ₖ (diagE 1).map Complex.ofReal
      + (diagE 2).map Complex.ofReal ⊗ₖ (diagE 2).map Complex.ofReal
      + ((1 / 2 : ℝ) : ℂ) •
          ((symE 0 1).map Complex.ofReal ⊗ₖ (symE 0 1).map Complex.ofReal
           + (symE 0 2).map Complex.ofReal ⊗ₖ (symE 0 2).map Complex.ofReal
           + (symE 1 2).map Complex.ofReal ⊗ₖ (symE 1 2).map Complex.ofReal)
      + ((1 / 2 : ℝ) : ℂ) • (∑ α : Fin 3, Gc α ⊗ₖ Gc α) = K9C := by
    rw [hG]
    ext ⟨a, b⟩ ⟨c, d⟩
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;>
      simp [diagE, symE, swap9C, K9C, kroneckerMap_apply] <;> norm_num
  rw [exchangeC_sq_eq, exchangeC_eq]
  ext ⟨a, b⟩ ⟨c, d⟩
  have hG_at := congr_fun (congr_fun hG (a, b)) (c, d)
  have hSym_at := congr_fun (congr_fun hSym (a, b)) (c, d)
  simp only [Matrix.map_apply, sum_fin10, siteFactor, kroneckerMap_apply,
    Matrix.smul_apply, smul_eq_mul, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
    Complex.ofReal_add, Complex.ofReal_mul, Matrix.neg_apply, Matrix.sub_apply, Matrix.add_apply,
    Matrix.one_apply, Prod.mk.injEq]
  simp only [Matrix.sum_apply, Fin.sum_univ_three, kroneckerMap_apply, Gc, Matrix.map_apply,
    Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] at hG_at hSym_at
  have h1c : Complex.ofReal (if a = c then (1 : ℝ) else 0) *
      Complex.ofReal (if b = d then (1 : ℝ) else 0) =
      if a = c ∧ b = d then (1 : ℂ) else 0 := by
    by_cases hac : a = c <;> by_cases hbd : b = d <;> simp [hac, hbd]
  push_cast at hsqG hsqH hG_at hSym_at
  linear_combination
    ((G 0 a c : ℂ) * (G 0 b d : ℂ) + (G 1 a c : ℂ) * (G 1 b d : ℂ) +
      (G 2 a c : ℂ) * (G 2 b d : ℂ)) * hsqG
    + ((diagE 0 a c : ℂ) * (diagE 0 b d : ℂ) + (diagE 1 a c : ℂ) * (diagE 1 b d : ℂ) +
        (diagE 2 a c : ℂ) * (diagE 2 b d : ℂ) +
        Complex.ofReal (if a = c then (1 : ℝ) else 0) *
          Complex.ofReal (if b = d then (1 : ℝ) else 0)) * hsqL
    + ((symE 0 1 a c : ℂ) * (symE 0 1 b d : ℂ) + (symE 0 2 a c : ℂ) * (symE 0 2 b d : ℂ) +
        (symE 1 2 a c : ℂ) * (symE 1 2 b d : ℂ)) * hsqH
    + hG_at + (lam : ℂ) * hSym_at + (lam : ℂ) * h1c

/-- For every `0 ≤ lam`, the intra-cell on-site term of `model lam δ` is the strong BLBQ bond
`(1 + δ) (S₁ · S₂ - lam (S₁ · S₂)²)`. -/
theorem oc_eq {lam : ℝ} (hlam : 0 ≤ lam) (δ : ℝ) :
    (model lam δ).oc =
      ((1 + δ : ℝ) : ℂ) • (exchangeC - (lam : ℂ) • (exchangeC * exchangeC)) := by
  have h := sum_siteFactor_kronecker hlam
  ext p q
  have hpq := congr_fun (congr_fun h p) q
  simp only [RPRing.oc, model, Matrix.map_apply, Matrix.smul_apply, smul_eq_mul,
    Complex.ofReal_neg, Complex.ofReal_mul]
  simp only [Matrix.map_apply, Matrix.neg_apply] at hpq
  rw [hpq]
  ring

/-- For every `0 ≤ lam` and `δ ≤ 1`, the inter-cell bond matrix of `model lam δ` acts on the second
spin of the left cell and the first spin of the right cell as the weak BLBQ bond
`(1 - δ) (S_b · S_c - lam (S_b · S_c)²)`. -/
theorem bondMatrix_eq {lam δ : ℝ} (hlam : 0 ≤ lam) (hδ : δ ≤ 1) (a b c d a' b' c' d' : Fin 3) :
    (model lam δ).bondMatrix ((a, b), (c, d)) ((a', b'), (c', d')) =
      (if a = a' then (1 : ℂ) else 0) * (if d = d' then 1 else 0) *
        (((1 - δ : ℝ) : ℂ) *
          (exchangeC - (lam : ℂ) • (exchangeC * exchangeC)) (b, c) (b', c')) := by
  have hsq : ((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((Real.sqrt (1 - δ) : ℝ) : ℂ) =
      ((1 - δ : ℝ) : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by linarith)]
  have hDc (α : Fin 10) : (model lam δ).Dc α =
      ((Real.sqrt (1 - δ) : ℝ) : ℂ) • ((siteFactor lam α).map Complex.ofReal ⊗ₖ 1) := by
    have hreal : (model lam δ).refl * (model lam δ).C α * (model lam δ).refl =
        Real.sqrt (1 - δ) • (siteFactor lam α ⊗ₖ (1 : Matrix (Fin 3) (Fin 3) ℝ)) := by
      simp only [model, Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]
    have hmap : ((model lam δ).refl * (model lam δ).C α * (model lam δ).refl).map Complex.ofReal =
        (model lam δ).Dc α := by
      ext p q
      simp [RPRing.Dc, RPRing.Rc, RPRing.Cc, Matrix.mul_apply]
    rw [← hmap, hreal]
    ext ⟨x, y⟩ ⟨z, w⟩
    simp [kroneckerMap_apply, Matrix.one_apply]
    split_ifs <;> simp
  have hCc (α : Fin 10) : (model lam δ).Cc α =
      ((Real.sqrt (1 - δ) : ℝ) : ℂ) • (1 ⊗ₖ (siteFactor lam α).map Complex.ofReal) := by
    ext ⟨x, y⟩ ⟨z, w⟩
    simp [RPRing.Cc, model, kroneckerMap_apply, Matrix.one_apply]
    split_ifs <;> simp
  have hsum := congr_fun (congr_fun (sum_siteFactor_kronecker hlam) (b, c)) (b', c')
  simp only [Matrix.map_apply, Matrix.sum_apply, kroneckerMap_apply, Complex.ofReal_sum,
    Complex.ofReal_mul, Matrix.neg_apply] at hsum
  simp only [RPRing.bondMatrix, Matrix.neg_apply, Matrix.sum_apply, hCc, hDc,
    kroneckerMap_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply, Matrix.map_apply]
  have hfac :
      ∑ α : Fin 10,
        ((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((if a = a' then (1 : ℂ) else 0) *
          (siteFactor lam α b b' : ℂ)) *
        (((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((siteFactor lam α c c' : ℂ) *
          (if d = d' then (1 : ℂ) else 0))) =
      ((Real.sqrt (1 - δ) : ℝ) : ℂ) * ((Real.sqrt (1 - δ) : ℝ) : ℂ) *
        ((if a = a' then (1 : ℂ) else 0) * (if d = d' then 1 else 0)) *
        ∑ α : Fin 10, (siteFactor lam α b b' : ℂ) * (siteFactor lam α c c' : ℂ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun α _ ↦ ?_
    ring
  rw [hfac, hsq, hsum]
  ring

end Leaderboard.Models.SpinOneBLBQDimerized
