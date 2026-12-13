import SpinTwo.PowerSums
import SpinTwo.Gap

/-! Paper V, Sections VII and VIII. Read projectedGap for the precise remaining inputs.
R i j denotes log(F(Nᵢ, βⱼ)) / (Nᵢ Nⱼ), where βⱼ = 9 Nⱼ / 32. -/
noncomputable section
namespace SpinTwo

open Real

/-- All scales are physical even rings, including the doubling tail. -/
theorem realizable : ∀ i, ∃ n : ℕ, Even n ∧ (n:ℝ) = N i
  | 0 => ⟨256, by decide, by norm_num [N, ratio]⟩
  | 1 => ⟨384, by decide, by norm_num [N, ratio]⟩
  | 2 => ⟨576, by decide, by norm_num [N, ratio]⟩
  | 3 => ⟨864, by decide, by norm_num [N, ratio]⟩
  | 4 => ⟨1296, by decide, by norm_num [N, ratio]⟩
  | 5 => ⟨1944, by decide, by norm_num [N, ratio]⟩
  | 6 => ⟨2916, by decide, by norm_num [N, ratio]⟩
  | 7 => ⟨4374, by decide, by norm_num [N, ratio]⟩
  | i + 8 =>
    let ⟨n,_,hn⟩ := realizable (i+7)
    ⟨n+n, ⟨n,rfl⟩, by simp only [N.eq_2 (i+7), Nat.cast_add, hn, ratio]; simp; ring⟩

def sites (i : ℕ) := (realizable i).choose

theorem siteLength (i : ℕ) : (sites i:ℝ) = N i := (realizable i).choose_spec.2

theorem siteEven (i : ℕ) : Even (sites i) := (realizable i).choose_spec.1

theorem siteZero : sites 0 = 256 :=
  have h : (sites 0:ℝ) = 256 := siteLength 0
  by exact_mod_cast h

/-- Analytic inputs on the projected trace, independent of the two numerical bounds. -/
structure Projected (F : ℕ → ℝ → ℝ) (R : Grid) : Prop where
  grid : ∀ i j, F (sites i) (beta (N j)) = exp (R i j * N j * N i)
  directions : Directions R
  bulk : ∀ ε > (0:ℝ), ∃ k, ∀ j ≥ k, edgeRate R j ≤ ε
  space : ∀ n L : ℕ, Even n → Even L → 0 < n → n ≤ L → ∀ t : ℝ, 0 < t →
    Lift (F n t) (F L t) ((L:ℝ) / n)

variable {F : ℕ → ℝ → ℝ} {R : Grid}

theorem Projected.start (h : Projected F R) : level 0 (edgeRate R 0) ≤ F 256 72 :=
  have h₁ := (h.directions.rows 0).decreasing (nPos _) 0
  have h₂ := (h.directions.cols 0).decreasing (nPos _) 0
  have hmax : edgeRate R 0 ≤ R 0 0 := max_le h₁ h₂
  have h₃ : F 256 72 = exp (R 0 0 * N 0 * N 0) := by
    simpa [siteZero, show beta (N 0) = 72 by norm_num [N, beta]] using h.grid 0 0
  (exp_le_exp.mpr (mul_le_mul_of_nonneg_right hmax (sq_nonneg (N 0)))).trans_eq
    (by rw [h₃, sq, mul_assoc])


theorem Projected.extend (h : Projected F R) (L : ℕ) (even : Even L) (j : ℕ)
    (hl : ratio j ≤ L / N j) :
    F L (beta (N j)) ≤ level j (edgeRate R j) ^ ((L:ℝ) / N j) :=
  have hn := nPos j
  have hn' := nPos (j+1)
  have he : N (j+1) ≤ L := by
    simpa [N.eq_2 j, mul_comm] using (le_div_iff₀ hn).mp hl
  have hs : sites (j+1) ≤ L := by exact_mod_cast ((siteLength (j+1)).trans_le he)
  have hp : 0 < sites (j+1) := by exact_mod_cast (hn'.trans_eq (siteLength (j+1)).symm)
  have ht : 0 < beta (N j) := div_pos (mul_pos (by norm_num) hn) (by norm_num)
  have he' : (sites (j+1):ℝ) ≤ L := (siteLength _).trans_le he
  have power := (h.space _ L (siteEven (j+1)) even hp hs _ ht).bound
    ((one_le_div (hn'.trans_eq (siteLength _).symm)).mpr he')
  calc
    _ ≤ _ := power
    _ = exp (R (j+1) j * N j * L) := by
      rw [h.grid, siteLength, ← exp_mul]
      congr 1
      field_simp
    _ ≤ exp (edgeRate R j * N j * L) :=
      exp_le_exp.mpr (mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right (le_max_right _ _) hn.le) (Nat.cast_nonneg _))
    _ = _ := by rw [level, ← exp_mul]; congr 1; field_simp

theorem Projected.laws (h : Projected F R) : TraceLaws F (edgeRate R) :=
  have lift (L : ℕ) (even : Even L) (size : 512 ≤ L) :=
    h.space 256 L (by decide) even (by decide) (by omega) 32 (by norm_num)
  have pos : 0 ≤ F 256 32 :=
    let ⟨z,hz,hx,_⟩ := lift 512 (by decide) le_rfl
    (hz 0).trans ((hx.summable.le_tsum 0 (fun j _ => hz j)).trans_eq hx.tsum_eq)
  ⟨h.directions.moments,h.bulk,h.start,h.extend,fun L even size =>
    have hL : 512 ≤ (L:ℝ) := by exact_mod_cast size
    by simpa using (lift L even size).bound (by push_cast; linarith),pos⟩

/-- Uniform lower bound from the two projected trace enclosures.
The caller supplies the trace representations, bulk limit and physical detection. -/
theorem projectedGap (h : Projected F R)
    (s72 : F 256 72 ≤ 1.068) (s32 : F 256 32 ≤ 1.36) (E₀ E₁ : ℕ → ℝ)
    (physical : ∀ L, Even L → 512 ≤ L → Detected F L (E₁ L - E₀ L))
    (L : ℕ) (even : Even L) (size : 512 ≤ L) : 1 / 100 ≤ E₁ L - E₀ L :=
  gap h.laws s72 s32 E₀ E₁ physical L even size

#print axioms projectedGap

end SpinTwo
