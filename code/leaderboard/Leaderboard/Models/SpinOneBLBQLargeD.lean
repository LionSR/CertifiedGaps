/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Models.SpinOneLargeD

/-!
# The spin-1 bilinear–biquadratic chain with single-ion anisotropy

The periodic spin-1 bilinear–biquadratic (BLBQ) chain with single-ion anisotropy `D` on `L` sites
in the Cartesian basis `(S^α)_{ab} = -i ε_{αab}` of `CertifiedGaps.SpinOne`:

`H_L = ∑ⱼ [ Sⱼ · Sⱼ₊₁ - λ (Sⱼ · Sⱼ₊₁)² ] + D ∑ⱼ (Sⱼᶻ)²`, `λ ≥ 0`.

With no constant shift and no frame change (`refl = 1`), the exact Cartesian identity
`S₁ · S₂ = SWAP - K` (`K = ∑_{a,b} |a,a⟩⟨b,b|`) gives `(S₁ · S₂)² = 1 + K`, yielding the
10-factor reflection-positivity decomposition (`model lam D`):

`-h = (1 + λ/2) ∑_α G_α ⊗ G_α + λ (1 ⊗ 1) + λ ∑_a E_{aa} ⊗ E_{aa} + (λ/2) ∑_{a<b} S_{ab} ⊗ S_{ab}`,

where `G_α = i S^α` are antisymmetric and `1, E_{aa}, S_{ab}` are symmetric (`bondMatrix_eq`), and
`o = D (Sᶻ)²` (`oc_eq`).
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.SpinOneBLBQLargeD

open CertifiedGaps CertifiedGaps.SpinOne CertifiedGaps.SpinOneLargeD

def E00 : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, 0, 0; 0, 0, 0]
def E11 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 0; 0, 1, 0; 0, 0, 0]
def E22 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 0; 0, 0, 0; 0, 0, 1]
def S01 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; 1, 0, 0; 0, 0, 0]
def S02 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 1; 0, 0, 0; 1, 0, 0]
def S12 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 0; 0, 0, 1; 0, 1, 0]

private theorem E00_T : E00ᵀ = E00 := by ext i j; fin_cases i <;> fin_cases j <;> simp [E00]
private theorem E11_T : E11ᵀ = E11 := by ext i j; fin_cases i <;> fin_cases j <;> simp [E11]
private theorem E22_T : E22ᵀ = E22 := by ext i j; fin_cases i <;> fin_cases j <;> simp [E22]
private theorem S01_T : S01ᵀ = S01 := by ext i j; fin_cases i <;> fin_cases j <;> simp [S01]
private theorem S02_T : S02ᵀ = S02 := by ext i j; fin_cases i <;> fin_cases j <;> simp [S02]
private theorem S12_T : S12ᵀ = S12 := by ext i j; fin_cases i <;> fin_cases j <;> simp [S12]

/-- The spin-1 BLBQ chain with single-ion anisotropy `(λ, D)` as a reflection-positive ring in
the unrotated Cartesian basis (`refl = 1`, zero constant shift). -/
noncomputable def model (lam D : ℝ) : RPRing (Fin 3) (Fin 10) where
  C α :=
    match α with
    | ⟨0, _⟩ => Real.sqrt (1 + lam / 2) • G 0
    | ⟨1, _⟩ => Real.sqrt (1 + lam / 2) • G 1
    | ⟨2, _⟩ => Real.sqrt (1 + lam / 2) • G 2
    | ⟨3, _⟩ => Real.sqrt lam • 1
    | ⟨4, _⟩ => Real.sqrt lam • E00
    | ⟨5, _⟩ => Real.sqrt lam • E11
    | ⟨6, _⟩ => Real.sqrt lam • E22
    | ⟨7, _⟩ => Real.sqrt (lam / 2) • S01
    | ⟨8, _⟩ => Real.sqrt (lam / 2) • S02
    | ⟨9, _⟩ => Real.sqrt (lam / 2) • S12
  o := D • Sz2
  C_symm α := by
    fin_cases α
    · exact .inr (by simp [transpose_smul, G_transpose 0])
    · exact .inr (by simp [transpose_smul, G_transpose 1])
    · exact .inr (by simp [transpose_smul, G_transpose 2])
    · exact .inl (by simp [transpose_smul])
    · exact .inl (by simp [transpose_smul, E00_T])
    · exact .inl (by simp [transpose_smul, E11_T])
    · exact .inl (by simp [transpose_smul, E22_T])
    · exact .inl (by simp [transpose_smul, S01_T])
    · exact .inl (by simp [transpose_smul, S02_T])
    · exact .inl (by simp [transpose_smul, S12_T])
  o_symm := by ext i j; fin_cases i <;> fin_cases j <;> simp [Sz2]

/-- The on-site term of `model lam D` is `D (Sᶻ)²`. -/
theorem oc_eq (lam D : ℝ) :
    (model lam D).oc = (D : ℂ) • (SpinOne.S 2 * SpinOne.S 2) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [RPRing.oc, model, Sz2, SpinOne.S, SpinOne.leviCivita, Matrix.mul_apply,
      Fin.sum_univ_three]

private def swap9 : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  Matrix.of fun p q ↦ if p.1 = q.2 ∧ p.2 = q.1 then 1 else 0

private def K9 : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  Matrix.of fun p q ↦ if p.1 = p.2 ∧ q.1 = q.2 then 1 else 0

private theorem swap9_mul_swap9 : swap9 * swap9 = 1 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [swap9, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply, Prod.mk.injEq,
    Fintype.sum_prod_type]
  rw [Finset.sum_eq_single b]
  · rw [Finset.sum_eq_single a]
    · by_cases hac : a = c <;> by_cases hbe : b = e <;> simp [hac, hbe]
    · intro x _ hx; simp [Ne.symm hx]
    · intro h; exact absurd (Finset.mem_univ a) h
  · intro y _ hy; simp [Ne.symm hy]
  · intro h; exact absurd (Finset.mem_univ b) h

private theorem swap9_mul_K9 : swap9 * K9 = K9 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [swap9, K9, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
  rw [Finset.sum_eq_single b]
  · rw [Finset.sum_eq_single a]
    · by_cases hab : a = b <;> by_cases hce : c = e <;> simp [hab, hce, eq_comm]
    · intro x _ hx; simp [Ne.symm hx]
    · intro h; exact absurd (Finset.mem_univ a) h
  · intro y _ hy; simp [Ne.symm hy]
  · intro h; exact absurd (Finset.mem_univ b) h

private theorem K9_mul_swap9 : K9 * swap9 = K9 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [swap9, K9, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
  rw [Finset.sum_eq_single e]
  · rw [Finset.sum_eq_single c]
    · by_cases hab : a = b <;> by_cases hce : c = e <;> simp [hab, hce, eq_comm]
    · intro x _ hx; simp [hx]
    · intro h; exact absurd (Finset.mem_univ c) h
  · intro y _ hy; simp [hy]
  · intro h; exact absurd (Finset.mem_univ e) h

private theorem K9_mul_K9 : K9 * K9 = (3 : ℂ) • K9 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [K9, Matrix.mul_apply, Matrix.of_apply, Matrix.smul_apply, smul_eq_mul,
    Fintype.sum_prod_type]
  by_cases hab : a = b <;> by_cases hce : c = e
  · subst hab; subst hce
    simp
  · simp [hab, hce]
  · simp [hab, hce]
  · simp [hab, hce]

private theorem G_sum_eq :
    (G 0).map Complex.ofReal ⊗ₖ (G 0).map Complex.ofReal +
      (G 1).map Complex.ofReal ⊗ₖ (G 1).map Complex.ofReal +
      (G 2).map Complex.ofReal ⊗ₖ (G 2).map Complex.ofReal = K9 - swap9 := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.map_apply, kroneckerMap_apply,
    G, K9, swap9, Matrix.of_apply]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    simp [SpinOne.leviCivita]

private theorem exchange_eq : SpinOne.exchange = swap9 - K9 := by
  have h0 := SpinOneLargeD.bondMatrix_eq 0
  rw [RPRing.bondMatrix] at h0
  simp_rw [(SpinOneLargeD.model 0).Dc_eq_of_refl rfl] at h0
  rw [Fin.sum_univ_three] at h0
  change -((G 0).map Complex.ofReal ⊗ₖ (G 0).map Complex.ofReal +
      (G 1).map Complex.ofReal ⊗ₖ (G 1).map Complex.ofReal +
      (G 2).map Complex.ofReal ⊗ₖ (G 2).map Complex.ofReal) = SpinOne.exchange at h0
  rw [← h0, G_sum_eq, neg_sub]

private theorem exchange_sq_eq :
    SpinOne.exchange * SpinOne.exchange = 1 + K9 := by
  rw [exchange_eq, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub,
    swap9_mul_swap9, swap9_mul_K9, K9_mul_swap9, K9_mul_K9]
  ext p q
  simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

private theorem sym_sum_eq :
    E00.map Complex.ofReal ⊗ₖ E00.map Complex.ofReal +
      E11.map Complex.ofReal ⊗ₖ E11.map Complex.ofReal +
      E22.map Complex.ofReal ⊗ₖ E22.map Complex.ofReal +
      ((1 / 2 : ℝ) : ℂ) • (S01.map Complex.ofReal ⊗ₖ S01.map Complex.ofReal +
        S02.map Complex.ofReal ⊗ₖ S02.map Complex.ofReal +
        S12.map Complex.ofReal ⊗ₖ S12.map Complex.ofReal) =
      ((1 / 2 : ℝ) : ℂ) • (K9 + swap9) := by
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Matrix.map_apply,
    kroneckerMap_apply, E00, E11, E22, S01, S02, S12, K9, swap9, Matrix.of_apply]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;> norm_num

private theorem map_smul_kron (r : ℝ) (hr : 0 ≤ r) (A : Matrix (Fin 3) (Fin 3) ℝ) :
    ((Real.sqrt r • A).map Complex.ofReal) ⊗ₖ ((Real.sqrt r • A).map Complex.ofReal) =
      (r : ℂ) • (A.map Complex.ofReal ⊗ₖ A.map Complex.ofReal) := by
  have h1 : (Real.sqrt r • A).map Complex.ofReal =
      ((Real.sqrt r : ℝ) : ℂ) • A.map Complex.ofReal := by
    ext i j; simp [Complex.ofReal_mul]
  rw [h1, smul_kronecker, kronecker_smul, smul_smul, ← Complex.ofReal_mul, Real.mul_self_sqrt hr]

private theorem sum_fin10 {M : Type*} [AddCommMonoid M] (f : Fin 10 → M) :
    ∑ i : Fin 10, f i =
      f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 + f 8 + f 9 := by
  simp [Fin.sum_univ_succ, add_assoc]

/-- For every `λ ≥ 0`, the bond matrix of `model lam D` is the exact spin-1 BLBQ bond
`S₁ · S₂ - λ (S₁ · S₂)²`. -/
theorem bondMatrix_eq {lam : ℝ} (hlam : 0 ≤ lam) (D : ℝ) :
    (model lam D).bondMatrix =
      SpinOne.exchange - (lam : ℂ) • (SpinOne.exchange * SpinOne.exchange) := by
  have hDc (α : Fin 10) : (model lam D).Dc α = (model lam D).Cc α :=
    (model lam D).Dc_eq_of_refl rfl α
  rw [RPRing.bondMatrix]
  simp_rw [hDc]
  rw [sum_fin10]
  change -(
    ((Real.sqrt (1 + lam / 2) • G 0).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (1 + lam / 2) • G 0).map Complex.ofReal) +
    ((Real.sqrt (1 + lam / 2) • G 1).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (1 + lam / 2) • G 1).map Complex.ofReal) +
    ((Real.sqrt (1 + lam / 2) • G 2).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (1 + lam / 2) • G 2).map Complex.ofReal) +
    ((Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt lam • (1 : Matrix (Fin 3) (Fin 3) ℝ)).map Complex.ofReal) +
    ((Real.sqrt lam • E00).map Complex.ofReal) ⊗ₖ ((Real.sqrt lam • E00).map Complex.ofReal) +
    ((Real.sqrt lam • E11).map Complex.ofReal) ⊗ₖ ((Real.sqrt lam • E11).map Complex.ofReal) +
    ((Real.sqrt lam • E22).map Complex.ofReal) ⊗ₖ ((Real.sqrt lam • E22).map Complex.ofReal) +
    ((Real.sqrt (lam / 2) • S01).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (lam / 2) • S01).map Complex.ofReal) +
    ((Real.sqrt (lam / 2) • S02).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (lam / 2) • S02).map Complex.ofReal) +
    ((Real.sqrt (lam / 2) • S12).map Complex.ofReal) ⊗ₖ
      ((Real.sqrt (lam / 2) • S12).map Complex.ofReal)) = _
  rw [map_smul_kron _ (by linarith), map_smul_kron _ (by linarith), map_smul_kron _ (by linarith),
    map_smul_kron _ hlam, map_smul_kron _ hlam, map_smul_kron _ hlam, map_smul_kron _ hlam,
    map_smul_kron _ (by linarith), map_smul_kron _ (by linarith), map_smul_kron _ (by linarith)]
  have h1map : (1 : Matrix (Fin 3) (Fin 3) ℝ).map Complex.ofReal ⊗ₖ
      (1 : Matrix (Fin 3) (Fin 3) ℝ).map Complex.ofReal = 1 := by
    ext ⟨a, b⟩ ⟨c, e⟩
    by_cases hac : a = c <;> by_cases hbe : b = e <;>
      simp [kroneckerMap_apply, Matrix.one_apply, hac, hbe]
  rw [h1map, exchange_sq_eq, exchange_eq]
  have hG := G_sum_eq
  have hS := sym_sum_eq
  set g0 := (G 0).map Complex.ofReal ⊗ₖ (G 0).map Complex.ofReal
  set g1 := (G 1).map Complex.ofReal ⊗ₖ (G 1).map Complex.ofReal
  set g2 := (G 2).map Complex.ofReal ⊗ₖ (G 2).map Complex.ofReal
  set e0 := E00.map Complex.ofReal ⊗ₖ E00.map Complex.ofReal
  set e1 := E11.map Complex.ofReal ⊗ₖ E11.map Complex.ofReal
  set e2 := E22.map Complex.ofReal ⊗ₖ E22.map Complex.ofReal
  set s0 := S01.map Complex.ofReal ⊗ₖ S01.map Complex.ofReal
  set s1 := S02.map Complex.ofReal ⊗ₖ S02.map Complex.ofReal
  set s2 := S12.map Complex.ofReal ⊗ₖ S12.map Complex.ofReal
  have hgroup :
      ((1 + lam / 2 : ℝ) : ℂ) • g0 + ((1 + lam / 2 : ℝ) : ℂ) • g1 + ((1 + lam / 2 : ℝ) : ℂ) • g2 +
        (lam : ℂ) • (1 : Matrix (Fin 3 × Fin 3) _ ℂ) +
        (lam : ℂ) • e0 + (lam : ℂ) • e1 + (lam : ℂ) • e2 +
        ((lam / 2 : ℝ) : ℂ) • s0 + ((lam / 2 : ℝ) : ℂ) • s1 + ((lam / 2 : ℝ) : ℂ) • s2 =
      ((1 + lam / 2 : ℝ) : ℂ) • (g0 + g1 + g2) + (lam : ℂ) • 1 +
        (lam : ℂ) • (e0 + e1 + e2 + ((1 / 2 : ℝ) : ℂ) • (s0 + s1 + s2)) := by
    ext p q
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
    push_cast
    ring
  rw [hgroup, hG, hS]
  ext p q
  simp only [Matrix.neg_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  push_cast
  ring

end Leaderboard.Models.SpinOneBLBQLargeD
