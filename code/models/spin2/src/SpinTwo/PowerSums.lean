import SpinTwo.Comparison

/-! A power sum in one direction gives a decreasing normalized log trace. -/
noncomputable section
namespace SpinTwo

open Real Filter

/-- Two moments of the same list. Zero padding accommodates finite spectra. -/
def Lift (x y p : ℝ) : Prop :=
  ∃ z : ℕ → ℝ, (∀ i, 0 ≤ z i) ∧ HasSum z x ∧ HasSum (fun i => z i ^ p) y

theorem Lift.bound {x y p : ℝ} (h : Lift x y p) (hp : 1 ≤ p) : y ≤ x ^ p :=
  let ⟨z,hz,hx,hy⟩ := h
  have cap (i) := (hx.summable.le_tsum i (fun j _ => hz j)).trans_eq hx.tsum_eq
  have hn := (hz 0).trans (cap 0)
  have mass (s) := (hx.summable.sum_le_tsum s (fun j _ => hz j)).trans_eq hx.tsum_eq
  le_of_tendsto hy (Eventually.of_forall fun s =>
    (massPower hp s z hz (fun i _ => cap i)).trans
      ((mul_le_mul_of_nonneg_left (mass s) (rpow_nonneg hn _)).trans_eq (factor hp)))

/-- The rates f i are log traces divided by N i times the fixed length n. -/
def Line (n : ℝ) (f : ℕ → ℝ) : Prop :=
  ∃ w : ℕ → ℝ, (∀ l, 0 ≤ w l) ∧
    ∀ i, HasSum (fun l => w l ^ N i) (exp (f i * n * N i))

variable {n : ℝ} {f : ℕ → ℝ}

theorem Line.decreasing (line : Line n f) (hn : 0 < n) (i : ℕ) :
    f (i+1) ≤ f i :=
  let ⟨w,hw,hs⟩ := line
  have h : Lift (exp (f i * n * N i)) (exp (f (i+1) * n * N (i+1))) (ratio i) :=
    ⟨_, fun l => rpow_nonneg (hw l) _, hs i, by
      simpa only [N, rpow_mul (hw _) ] using hs (i+1)⟩
  have h₁ : 1 ≤ ratio i := (by norm_num : (1:ℝ) ≤ 1.5).trans (ratioBounds i).1
  have h₂ := (h.bound h₁).trans_eq (exp_mul _ _).symm
  have he : f (i+1) * n * N (i+1) ≤ f i * n * N (i+1) := by
    simpa only [N, mul_assoc] using exp_le_exp.mp h₂
  le_of_mul_le_mul_right (le_of_mul_le_mul_right he (nPos _)) hn


theorem Line.shift (line : Line n f) (μ : ℝ) : Line n (fun i => f i - μ) :=
  let ⟨w,hw,hs⟩ := line
  ⟨fun l => w l * exp (-μ*n), fun l => mul_nonneg (hw l) (exp_pos _).le, fun i =>
    have he : (f i - μ)*n*N i = f i*n*N i + (-μ*n)*N i := by ring
    by simpa only [he, exp_add, exp_mul (-μ*n), mul_rpow (hw _) (exp_pos _).le] using
      (hs i).mul_right (exp (-μ*n) ^ N i)⟩

abbrev Grid := ℕ → ℕ → ℝ

def edgeRate (R : Grid) (j : ℕ) := max (R j (j+1)) (R (j+1) j)

/-- Each column and each row admits its own spectrum. -/
structure Directions (R : Grid) : Prop where
  cols : ∀ k, Line (N k) (fun i => R i k)
  rows : ∀ k, Line (N k) (R k)

/-- Select the orientation attaining the maximum at the middle edge. -/
theorem Directions.select {R : Grid} (h : Directions R) (j : ℕ) :
    ∃ f, Line (N (j+2)) f ∧ f j ≤ edgeRate R j ∧
      f (j+1) = edgeRate R (j+1) ∧ f (j+3) ≤ edgeRate R (j+2) :=
  if e : R (j+2) (j+1) ≤ R (j+1) (j+2) then
    ⟨_, h.cols (j+2), ((h.rows j).decreasing (nPos j) (j+1)).trans (le_max_left _ _),
      (max_eq_left e).symm, le_max_right _ _⟩
  else
    ⟨_, h.rows (j+2), ((h.cols j).decreasing (nPos j) (j+1)).trans (le_max_right _ _),
      (max_eq_right (le_of_not_ge e)).symm, le_max_left _ _⟩


theorem volume (j : ℕ) (x : ℝ) :
    level j x ^ (ratio j * ratio (j+1)) = exp (x * N (j+2) * N j) := by
  rw [level, ← exp_mul, N.eq_2 (j+1), N.eq_2 j]
  congr 1; ring

/-- Derive the three moment bounds. A single term of the furthest sum
bounds the individual weight, so no maximum eigenvalue is needed. -/
theorem Directions.moments {R : Grid} (h : Directions R) : Moments (edgeRate R) :=
  fun j μ _ =>
  let ⟨f,line,hl,hm,hr⟩ := h.select j
  let ⟨w,hw,hs⟩ := line.shift μ
  let z := fun l => w l ^ N j
  have hz (l) : 0 ≤ z l := rpow_nonneg (hw l) _
  have bound (i) (x : ℝ) (hx : f i ≤ x) :
      exp ((f i-μ) * N (j+2) * N i) ≤ exp ((x-μ) * N (j+2) * N i) :=
    exp_le_exp.mpr (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_right (sub_le_sub hx le_rfl) (nPos _).le) (nPos _).le)
  have mass (s : Finset ℕ) : ∑ l ∈ s, z l ≤
      level j (edgeRate R j - μ) ^ (ratio j * ratio (j+1)) :=
    ((hs j).summable.sum_le_tsum s (fun l _ => hz l)).trans
      ((hs j).tsum_eq.trans_le ((bound j _ hl).trans_eq (volume j _).symm))
  have cap (l) : z l ^ (ratio j * ratio (j+1)) ≤ level (j+2) (edgeRate R (j+2) - μ) :=
    have he := ((hs (j+3)).summable.le_tsum l (fun k _ => rpow_nonneg (hw k) _)).trans
      ((hs (j+3)).tsum_eq.trans_le (bound (j+3) _ hr))
    have hw' : w l ≤ exp ((edgeRate R (j+2) - μ) * N (j+2)) :=
      (rpow_le_rpow_iff (hw l) (exp_pos _).le (nPos (j+3))).mp (he.trans_eq (exp_mul _ _))
    calc
      _ = w l ^ N (j+2) := by rw [N.eq_2 (j+1), N.eq_2 j, mul_assoc, rpow_mul (hw l)]
      _ ≤ _ := (rpow_le_rpow (hw l) hw' (nPos _).le).trans_eq
        (by rw [← exp_mul, level, sq, mul_assoc])
  have middle : exp ((f (j+1)-μ) * N (j+2) * N (j+1)) =
      level (j+1) (edgeRate R (j+1)-μ) ^ ratio (j+1) := by
    rw [hm, level, ← exp_mul, N.eq_2 (j+1)]
    congr 1; ring
  ⟨z,hz,mass,cap,by simpa only [z, ← rpow_mul (hw _), ← N.eq_2, middle] using hs (j+1)⟩


end SpinTwo
