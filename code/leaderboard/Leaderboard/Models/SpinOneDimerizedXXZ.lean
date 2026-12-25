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
# The dimerized spin-one XXZ chain

`H_L(Δ, δ) = ∑ⱼ [(1 - δ) h_XXZ(2j, 2j+1) + (1 + δ) h_XXZ(2j+1, 2j+2)]` on a periodic ring of
`L` two-spin cells (`2L` spin-one sites, `Δ ≥ 0`, `δ ∈ (0, 1)`), where
`h_XXZ(u, v) = S_u^x S_v^x + S_u^y S_v^y + Δ S_u^z S_v^z`.

In the physical Cartesian spin-one basis (`SpinOne.G`), `-S^α ⊗ S^α = G_α ⊗ G_α`. Grouping each
weak pair into a two-spin cell puts the strong bond `(1 + δ)` between neighboring cells and the
weak bond `(1 - δ)` on-site, with internal cell reflection `F = cellSwap`:

* bond factors `C_α = √(1 + δ) · w_α · (1 ⊗ G_α)` where `w₀ = w₁ = 1`, `w₂ = √Δ`, so
  `-h = ∑_α C_α ⊗ (F C_α F) = (1 + δ)(1 ⊗ S^x ⊗ S^x ⊗ 1 + 1 ⊗ S^y ⊗ S^y ⊗ 1 + Δ 1 ⊗ S^z ⊗ S^z ⊗ 1)`
  with no basis change;
* on-site term `o = -(1 - δ) ∑_α c_α (G_α ⊗ G_α) = (1 - δ) h_XXZ`, which is real symmetric and
  commutes with `cellSwap`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneDimerizedXXZ

open CertifiedGaps CertifiedGaps.SpinOne

/-- Component coupling `c_α(Δ)`: `1` for `x, y` (`α = 0, 1`) and `Δ` for `z` (`α = 2`). -/
def coeff (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Δ]

/-- Square-root weight `w_α(Δ)` satisfying `(w_α(Δ))² = coeff Δ α` for `Δ ≥ 0`. -/
noncomputable def weight (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Real.sqrt Δ]

theorem weight_sq {Δ : ℝ} (hΔ : 0 ≤ Δ) (α : Fin 3) : weight Δ α ^ 2 = coeff Δ α := by
  fin_cases α <;> simp [weight, coeff, Real.sq_sqrt hΔ]

/-- Physical two-site spin-1 XXZ exchange `S^x ⊗ S^x + S^y ⊗ S^y + Δ S^z ⊗ S^z` in the
Cartesian basis. -/
noncomputable def xxzExchange (Δ : ℝ) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  ∑ α : Fin 3, (coeff Δ α : ℂ) • (S α ⊗ₖ S α)

/-- Real-matrix form `-(∑_α c_α (G_α ⊗ G_α))` of the XXZ exchange. -/
def xxzReal (Δ : ℝ) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℝ :=
  ∑ α : Fin 3, coeff Δ α • (G α ⊗ₖ G α)

theorem xxzReal_transpose (Δ : ℝ) : (xxzReal Δ)ᵀ = xxzReal Δ := by
  unfold xxzReal
  rw [transpose_sum]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  rw [transpose_smul, ← kroneckerMap_transpose, G_transpose]
  ext ⟨a, b⟩ ⟨c, e⟩
  simp [kroneckerMap_apply]

theorem cellSwap_conj_xxzReal (Δ : ℝ) :
    cellSwap * xxzReal Δ * cellSwap = xxzReal Δ := by
  unfold xxzReal
  rw [Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]

/-- The dimerized spin-1 XXZ chain as a reflection-positive ring of weak pairs, directly in
the physical Cartesian basis. -/
noncomputable def model (Δ δ : ℝ) : RPRing (Fin 3 × Fin 3) (Fin 3) where
  C α := (Real.sqrt (1 + δ) * weight Δ α) • (1 ⊗ₖ G α)
  o := -(1 - δ) • xxzReal Δ
  C_symm α := transpose_smul_eq_or _
    (transpose_kronecker_eq_or (.inl transpose_one) (.inr (G_transpose α)))
  o_symm := by rw [transpose_smul, xxzReal_transpose]
  refl := cellSwap
  refl_symm := cellSwap_transpose
  refl_sq := cellSwap_mul_cellSwap
  refl_o := by rw [Matrix.mul_smul, Matrix.smul_mul, cellSwap_conj_xxzReal]

/-- The complex on-site term of `model Δ δ` equals the physical weak bond `(1 - δ) h_XXZ`. -/
theorem oc_eq (Δ δ : ℝ) :
    (model Δ δ).oc = ((1 - δ : ℝ) : ℂ) • xxzExchange Δ := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [RPRing.oc, model, xxzReal, xxzExchange, Matrix.map_apply, Matrix.smul_apply,
    Matrix.sum_apply, kroneckerMap_apply, smul_eq_mul, Complex.ofReal_mul, Complex.ofReal_neg,
    Complex.ofReal_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  have hm := congrFun (congrFun (map_G_kronecker α) (a, b)) (c, e)
  simp only [Matrix.neg_apply, kroneckerMap_apply, Matrix.map_apply] at hm
  linear_combination -(((1 - δ : ℝ) : ℂ) * (coeff Δ α : ℂ)) * hm

/-- The reflected bond term of `model Δ δ` equals the physical strong bond
`(1 + δ) (1 ⊗ S^x ⊗ S^x ⊗ 1 + 1 ⊗ S^y ⊗ S^y ⊗ 1 + Δ 1 ⊗ S^z ⊗ S^z ⊗ 1)`. -/
theorem bond_eq {Δ δ : ℝ} (hΔ : 0 ≤ Δ) (hδ : -1 ≤ δ) :
    -∑ α : Fin 3, (model Δ δ).Cc α ⊗ₖ (model Δ δ).Dc α =
      ((1 + δ : ℝ) : ℂ) • ∑ α : Fin 3,
        (coeff Δ α : ℂ) • (((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ S α) ⊗ₖ
          (S α ⊗ₖ (1 : Matrix (Fin 3) (Fin 3) ℂ))) := by
  have hsq : Real.sqrt (1 + δ) ^ 2 = 1 + δ := Real.sq_sqrt (by linarith)
  rw [← Finset.sum_neg_distrib, Finset.smul_sum]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  have hD : (model Δ δ).Dc α =
      ((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) • ((G α).map Complex.ofReal ⊗ₖ 1) := by
    have h1 : (model Δ δ).Dc α =
        (cellSwap * (model Δ δ).C α * cellSwap).map Complex.ofReal := by
      ext p q
      simp only [RPRing.Dc, RPRing.Rc, RPRing.Cc, Matrix.mul_apply, Matrix.map_apply,
        Complex.ofReal_sum, Complex.ofReal_mul]
      rfl
    rw [h1]
    simp only [model, Matrix.mul_smul, Matrix.smul_mul, cellSwap_mul_kronecker_mul_cellSwap]
    ext ⟨a, b⟩ ⟨c, e⟩
    by_cases hbe : b = e <;>
      simp [Matrix.map_apply, kroneckerMap_apply, Complex.ofReal_mul, Matrix.one_apply, hbe]
  have hC : (model Δ δ).Cc α =
      ((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) • (1 ⊗ₖ (G α).map Complex.ofReal) := by
    simp only [RPRing.Cc, model]
    ext ⟨a, b⟩ ⟨c, e⟩
    by_cases hac : a = c <;>
      simp [Matrix.map_apply, kroneckerMap_apply, Complex.ofReal_mul, Matrix.one_apply, hac]
  rw [hC, hD]
  have hw : weight Δ α ^ 2 = coeff Δ α := weight_sq hΔ α
  ext ⟨⟨a, b⟩, ⟨c, d⟩⟩ ⟨⟨a', b'⟩, ⟨c', d'⟩⟩
  have hm := congrFun (congrFun (map_G_kronecker α) (b, c)) (b', c')
  simp only [Matrix.neg_apply, Matrix.smul_apply, kroneckerMap_apply, smul_eq_mul,
    Matrix.map_apply, Matrix.one_apply] at hm ⊢
  have hsc : ((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) *
      ((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) = ((1 + δ : ℝ) : ℂ) * (coeff Δ α : ℂ) := by
    rw [← Complex.ofReal_mul, ← Complex.ofReal_mul]
    congr 1
    calc
      Real.sqrt (1 + δ) * weight Δ α * (Real.sqrt (1 + δ) * weight Δ α)
          = Real.sqrt (1 + δ) ^ 2 * weight Δ α ^ 2 := by ring
      _ = (1 + δ) * coeff Δ α := by rw [hsq, hw]
  calc
    -(((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) *
        ((if a = a' then (1 : ℂ) else 0) * (G α b b' : ℂ)) *
        (((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) *
          ((G α c c' : ℂ) * (if d = d' then (1 : ℂ) else 0))))
        = (((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ) *
            ((Real.sqrt (1 + δ) * weight Δ α : ℝ) : ℂ)) *
          ((if a = a' then (1 : ℂ) else 0) * (-((G α b b' : ℂ) * (G α c c' : ℂ))) *
            (if d = d' then (1 : ℂ) else 0)) := by ring
    _ = ((1 + δ : ℝ) : ℂ) * (coeff Δ α : ℂ) *
          ((if a = a' then (1 : ℂ) else 0) * (S α b b' * S α c c') *
            (if d = d' then (1 : ℂ) else 0)) := by
        rw [hsc, hm, neg_neg]
    _ = ((1 + δ : ℝ) : ℂ) * ((coeff Δ α : ℂ) *
          (((if a = a' then (1 : ℂ) else 0) * S α b b') *
            (S α c c' * (if d = d' then (1 : ℂ) else 0)))) := by ring

end Leaderboard.Models.SpinOneDimerizedXXZ
