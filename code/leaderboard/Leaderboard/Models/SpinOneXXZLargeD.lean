/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Models.SpinOneLargeD

/-!
# The spin-one XXZ chain with single-ion anisotropy

`H_L = ∑ⱼ (Sˣⱼ Sˣⱼ₊₁ + Sʸⱼ Sʸⱼ₊₁ + Δ Sᶻⱼ Sᶻⱼ₊₁) + D ∑ⱼ (Sᶻⱼ)²` on a periodic ring of `L` sites,
in the physical Cartesian basis `(S^α)_{s s'} = -i ε_{α s s'}` of `SpinOne.S`. For every `Δ ≥ 0`
and `D ∈ ℝ`, it is a reflection-positive ring (`model Δ D`) with real antisymmetric bond factors
`C_α = w_α G_α` where `w = (1, 1, √Δ)` and `G_α = i S^α`, and real diagonal on-site term
`D (Sᶻ)² = D diag(1, 1, 0)` (`hamiltonian_eq`). No basis change is needed.

## Main results

* `Leaderboard.Models.SpinOneXXZLargeD.model`: the spin-1 XXZ-$D$ chain as an `RPRing`.
* `Leaderboard.Models.SpinOneXXZLargeD.bondMatrix_eq`: the bond matrix is the physical XXZ
  exchange `Sˣ⊗Sˣ + Sʸ⊗Sʸ + Δ Sᶻ⊗Sᶻ` whenever `0 ≤ Δ`.
* `Leaderboard.Models.SpinOneXXZLargeD.hamiltonian_eq`: the ring Hamiltonian equals the physical
  spin-1 XXZ-$D$ Hamiltonian whenever `0 ≤ Δ`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneXXZLargeD

open CertifiedGaps CertifiedGaps.SpinOne CertifiedGaps.SpinOneLargeD

/-- XXZ anisotropy weights `(1, 1, Δ)` on the `(x, y, z)` spin components. -/
def anisoWeight (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Δ]

/-- Square-root bond factor weights `(1, 1, √Δ)` on the `(x, y, z)` spin components. -/
noncomputable def anisoFactor (Δ : ℝ) : Fin 3 → ℝ := ![1, 1, Real.sqrt Δ]

theorem anisoFactor_mul_self {Δ : ℝ} (hΔ : 0 ≤ Δ) (α : Fin 3) :
    anisoFactor Δ α * anisoFactor Δ α = anisoWeight Δ α := by
  fin_cases α
  · simp [anisoFactor, anisoWeight]
  · simp [anisoFactor, anisoWeight]
  · simp [anisoFactor, anisoWeight, Real.mul_self_sqrt hΔ]

theorem anisoFactor_mul_self_complex {Δ : ℝ} (hΔ : 0 ≤ Δ) (α : Fin 3) :
    (anisoFactor Δ α : ℂ) * (anisoFactor Δ α : ℂ) = (anisoWeight Δ α : ℂ) := by
  rw [← Complex.ofReal_mul, anisoFactor_mul_self hΔ α]

/-- The spin-1 XXZ chain with exchange anisotropy `Δ` and single-ion anisotropy `D`, as a
reflection-positive ring in the physical Cartesian basis. -/
noncomputable def model (Δ D : ℝ) : RPRing (Fin 3) (Fin 3) where
  C := fun α ↦ anisoFactor Δ α • G α
  o := D • Sz2
  C_symm α := .inr (by rw [transpose_smul, G_transpose α, smul_neg])
  o_symm := by
    rw [transpose_smul]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Sz2]

/-- The physical spin-1 XXZ bond matrix `Sˣ⊗Sˣ + Sʸ⊗Sʸ + Δ Sᶻ⊗Sᶻ`. -/
noncomputable def xxzExchange (Δ : ℝ) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  ∑ α : Fin 3, ((anisoWeight Δ α : ℝ) : ℂ) • (SpinOne.S α ⊗ₖ SpinOne.S α)

/-- For `Δ ≥ 0`, the bond of `model Δ D` is the physical spin-1 XXZ exchange `xxzExchange Δ`. -/
theorem bondMatrix_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (D : ℝ) :
    (model Δ D).bondMatrix = xxzExchange Δ := by
  rw [RPRing.bondMatrix]
  simp_rw [(model Δ D).Dc_eq_of_refl rfl]
  rw [← Finset.sum_neg_distrib]
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [RPRing.Cc, model, G, xxzExchange, SpinOne.S,
    Matrix.neg_apply, Matrix.sum_apply, Matrix.smul_apply, kroneckerMap_apply,
    map_apply, of_apply, smul_eq_mul, Complex.ofReal_mul]
  refine Finset.sum_congr rfl fun α _ ↦ ?_
  have hsq := anisoFactor_mul_self_complex hΔ α
  push_cast
  linear_combination
    -((SpinOne.leviCivita α a c : ℂ) * (SpinOne.leviCivita α b e : ℂ)) * hsq -
      ((anisoWeight Δ α : ℂ) *
        (SpinOne.leviCivita α a c : ℂ) * (SpinOne.leviCivita α b e : ℂ)) * Complex.I_sq

/-- The on-site term of `model Δ D` is `D (Sᶻ)²`. -/
theorem oc_eq (Δ D : ℝ) :
    (model Δ D).oc = (D : ℂ) • (SpinOne.S 2 * SpinOne.S 2) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [RPRing.oc, model, Sz2, SpinOne.S, SpinOne.leviCivita,
      Matrix.mul_apply, Fin.sum_univ_three]

/-- For `Δ ≥ 0`, the ring Hamiltonian of `model Δ D` is
`∑ⱼ (SˣⱼSˣⱼ₊₁ + SʸⱼSʸⱼ₊₁ + Δ SᶻⱼSᶻⱼ₊₁) + D ∑ⱼ (Sᶻⱼ)²`. -/
theorem hamiltonian_eq {Δ : ℝ} (hΔ : 0 ≤ Δ) (D : ℝ) (L : ℕ) :
    (model Δ D).hamiltonian L =
      ∑ j : Fin L, bondOp j (finRotate L j) (xxzExchange Δ) +
        ∑ j : Fin L, siteOp j ((D : ℂ) • (SpinOne.S 2 * SpinOne.S 2)) := by
  simp only [RPRing.hamiltonian, RPRing.bond, RPRing.site, bondMatrix_eq hΔ, oc_eq]

end Leaderboard.Models.SpinOneXXZLargeD
