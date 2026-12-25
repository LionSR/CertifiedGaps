/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.ProjectedCriterion.PowerSums
public import CertifiedGaps.ProjectedCriterion.Gap

/-! Paper V, Sections VII and VIII. Read projectedGap for the precise remaining inputs.
R i j denotes log(F(Nᵢ, βⱼ)) / (Nᵢ Nⱼ), where βⱼ = 9 Nⱼ / 32. -/

@[expose] public section

noncomputable section
namespace CertifiedGaps.ProjectedCriterion

open Real

/-- All scales are physical even rings, including the doubling tail. -/
theorem realizable : ∀ i, ∃ n : ℕ, Even n ∧ (n : ℝ) = N i
  | 0 => ⟨256, by decide, by norm_num [N, ratio]⟩
  | 1 => ⟨384, by decide, by norm_num [N, ratio]⟩
  | 2 => ⟨576, by decide, by norm_num [N, ratio]⟩
  | 3 => ⟨864, by decide, by norm_num [N, ratio]⟩
  | 4 => ⟨1296, by decide, by norm_num [N, ratio]⟩
  | 5 => ⟨1944, by decide, by norm_num [N, ratio]⟩
  | 6 => ⟨2916, by decide, by norm_num [N, ratio]⟩
  | 7 => ⟨4374, by decide, by norm_num [N, ratio]⟩
  | i + 8 =>
    let ⟨n, _, hn⟩ := realizable (i + 7)
    ⟨n + n, ⟨n, rfl⟩, by simp only [N.eq_2 (i + 7), Nat.cast_add, hn, ratio]; simp; ring⟩

def sites (i : ℕ) := (realizable i).choose

theorem siteLength (i : ℕ) : (sites i : ℝ) = N i := (realizable i).choose_spec.2

theorem siteEven (i : ℕ) : Even (sites i) := (realizable i).choose_spec.1

theorem siteZero : sites 0 = 256 :=
  have h : (sites 0 : ℝ) = 256 := siteLength 0
  by exact_mod_cast h

theorem sitePos (i : ℕ) : 0 < sites i := by
  exact_mod_cast ((nPos i).trans_eq (siteLength i).symm)

theorem betaPos (i : ℕ) : 0 < beta (N i) :=
  div_pos (mul_pos (by norm_num) (nPos i)) (by norm_num)

/-- Normalize the logarithm by the grid area. -/
def rates (F : ℕ → ℝ → ℝ) : Grid :=
  fun i j => log (F (sites i) (beta (N j))) / (N j * N i)

/-- The two spectra and the bulk bound used by the comparison. -/
structure Projected (F : ℕ → ℝ → ℝ) : Prop where
  space : Spatial F
  time : ∀ i, ∃ w : ℕ → ℝ, (∀ k, 0 ≤ w k) ∧
    ∀ j, HasSum (fun k => w k ^ N j) (F (sites i) (beta (N j)))
  bulk : ∀ ε > (0 : ℝ), ∃ k, ∀ j ≥ k, edgeRate (rates F) j ≤ ε

variable {F : ℕ → ℝ → ℝ}

/-- The ground-state contribution at a single length makes the grid logarithms well defined. -/
theorem Projected.grid (h : Projected F) (pos : ∀ t > 0, 0 < F 512 t) (i j : ℕ) :
    F (sites i) (beta (N j)) = exp (rates F i j * N j * N i) := by
  have hp := h.space.pos (siteEven i) (show Even 512 by decide) (sitePos i)
    (by decide) (betaPos j) (pos _ (betaPos j))
  rw [rates, mul_assoc, div_mul_cancel₀ _ (mul_pos (nPos j) (nPos i)).ne', exp_log hp]

/-- The spatial spectrum supplies all columns, and the thermal spectrum all rows. -/
theorem Projected.directions (h : Projected F) (pos : ∀ t > 0, 0 < F 512 t) :
    Directions (rates F) := by
  constructor
  · intro j
    obtain ⟨w, hw, hs⟩ := h.space _ (betaPos j)
    refine ⟨w, hw, fun i => ?_⟩
    simpa only [siteLength, h.grid pos i j] using hs (sites i) (siteEven i) (sitePos i)
  · intro i
    obtain ⟨w, hw, hs⟩ := h.time i
    refine ⟨w, hw, fun j => ?_⟩
    rw [mul_right_comm, ← h.grid pos i j]
    exact hs j

theorem Projected.start (h : Projected F) (pos : ∀ t > 0, 0 < F 512 t) :
    level 0 (edgeRate (rates F) 0) ≤ F 256 72 :=
  have h₁ := ((h.directions pos).rows 0).decreasing (nPos _) 0
  have h₂ := ((h.directions pos).cols 0).decreasing (nPos _) 0
  have hmax : edgeRate (rates F) 0 ≤ rates F 0 0 := max_le h₁ h₂
  have h₃ : F 256 72 = exp (rates F 0 0 * N 0 * N 0) := by
    simpa [siteZero, show beta (N 0) = 72 by norm_num [N, beta]] using h.grid pos 0 0
  (exp_le_exp.mpr (mul_le_mul_of_nonneg_right hmax (sq_nonneg (N 0)))).trans_eq
    (by rw [h₃, sq, mul_assoc])

theorem Projected.extend (h : Projected F) (pos : ∀ t > 0, 0 < F 512 t)
    (L : ℕ) (even : Even L) (j : ℕ)
    (hl : ratio j ≤ L / N j) :
    F L (beta (N j)) ≤ level j (edgeRate (rates F) j) ^ ((L : ℝ) / N j) :=
  have hn := nPos j
  have hn' := nPos (j + 1)
  have he : N (j + 1) ≤ L := by
    simpa [N.eq_2 j, mul_comm] using (le_div_iff₀ hn).mp hl
  have hs : sites (j + 1) ≤ L := by exact_mod_cast ((siteLength (j + 1)).trans_le he)
  have hp := sitePos (j + 1)
  have ht := betaPos j
  have he' : (sites (j + 1) : ℝ) ≤ L := (siteLength _).trans_le he
  have power := (h.space.lift (siteEven (j + 1)) even hp (hp.trans_le hs) ht).bound
    ((one_le_div (hn'.trans_eq (siteLength _).symm)).mpr he')
  calc
    _ ≤ _ := power
    _ = exp (rates F (j + 1) j * N j * L) := by
      rw [h.grid pos, siteLength, ← exp_mul]
      congr 1
      field_simp
    _ ≤ exp (edgeRate (rates F) j * N j * L) :=
      exp_le_exp.mpr (mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right (le_max_right _ _) hn.le) (Nat.cast_nonneg _))
    _ = _ := by rw [level, ← exp_mul]; congr 1; field_simp

theorem Projected.laws (h : Projected F) (pos : ∀ t > 0, 0 < F 512 t) :
    TraceLaws F (edgeRate (rates F)) :=
  have lift (L : ℕ) (even : Even L) (size : 512 ≤ L) :=
    h.space.lift (show Even 256 by decide) even (by decide) (by omega)
      (show (0 : ℝ) < 32 by norm_num)
  have nonneg : 0 ≤ F 256 32 :=
    let ⟨z, hz, hx, _⟩ := lift 512 (by decide) le_rfl
    (hz 0).trans ((hx.summable.le_tsum 0 (fun j _ => hz j)).trans_eq hx.tsum_eq)
  ⟨(h.directions pos).moments, h.bulk, h.start pos, h.extend pos, fun L even size =>
    have hL : 512 ≤ (L : ℝ) := by exact_mod_cast size
    by simpa using (lift L even size).bound (by push_cast; linarith), nonneg⟩

/-- Uniform lower bound from the two projected trace enclosures.
The caller supplies the trace representations, bulk limit and physical detection. -/
theorem projectedGap (h : Projected F)
    (s72 : F 256 72 ≤ 1.068) (s32 : F 256 32 ≤ 1.36) (E₀ E₁ : ℕ → ℝ)
    (physical : ∀ L, Even L → 512 ≤ L → Detected F L (E₁ L - E₀ L))
    (L : ℕ) (even : Even L) (size : 512 ≤ L) : 1 / 100 < E₁ L - E₀ L :=
  have pos (t : ℝ) (ht : 0 < t) : 0 < F 512 t := by
    rcases physical 512 (by decide) le_rfl with h | h
    · linarith [h t ht, exp_pos (-t * (E₁ 512 - E₀ 512))]
    · have h₁ := h t ht
      exact lt_of_lt_of_le (by positivity) (le_trans h₁ (by linarith))
  gap (h.laws pos) s72 s32 E₀ E₁ physical L even size

end CertifiedGaps.ProjectedCriterion
