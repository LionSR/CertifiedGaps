/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.CollatzWielandt
import SeedKernel.Ising.Bridge

/-!
# The Ising ring in fields: bond form and Collatz–Wielandt lower bound

`IsingLongitudinal.model g h` is the ring `H_L = -∑ⱼ ZⱼZⱼ₊₁ - g ∑ⱼ Xⱼ - h ∑ⱼ Zⱼ`, built from a
bond term and an on-site term. This file gives the two forms of it used by the matrix-product
certificate of `CertifiedGroundStates.IsingGroundState`.

## Bond form

The transfer-matrix formulas of `CertifiedGroundStates.RingMPSVariance` are stated for
`ringHamiltonian B L = ∑ⱼ B_{j,j+1}`. On a ring of `L ≥ 2` sites the on-site term is absorbed
in the first site of each bond (`siteSum_eq_ringHamiltonian`), so that at `g = 1/4`, `h = 1/20`

  `ringHamiltonian (bondZ cast to ℂ) L = 20 H_L`,   `bondZ = -20 Z⊗Z - (5 X + Z)⊗1`

(`ringHamiltonian_bondC`), an integer two-site matrix that is not symmetric under the exchange
of the two sites; the formulas need real entries only.

## Collatz–Wielandt

In the `Z` basis the off-diagonal entries of `H_L` are `-g ≤ 0` (`hamiltonian_apply`), so a
positive vector `v` with `ℓ v ≤ H v` entrywise bounds the spectrum from below
(`spectrum_ge_of_mulVec`). For `g = 1/4`, `h = 1/20` and an integer vector given as a list
indexed by the configuration index of `SeedKernel.Ising.encode`, the entrywise inequality is
the Boolean `cwCheck`, evaluated by the kernel (`spectrum_ge_of_cwCheck`).
-/

open Matrix Finset
open scoped Kronecker

namespace CertifiedGroundStates.Ising

open CertifiedGaps CertifiedGaps.Spectral SeedKernel.Ising

/-! ### The on-site term as part of the bond -/

section BondForm

variable {d : Type} [Fintype d] [DecidableEq d]

omit [Fintype d] in
/-- A one-site operator is a two-site operator acting as the identity on the second site. -/
theorem siteOp_eq_bondOp_kronecker_one {L : ℕ} {j k : Fin L} (hjk : j ≠ k)
    (A : Matrix d d ℂ) : siteOp j A = bondOp j k (A ⊗ₖ (1 : Matrix d d ℂ)) := by
  rw [bondOp_kronecker hjk, siteOp]
  congr 1
  funext i
  split_ifs <;> rfl

omit [Fintype d] in
/-- On a ring of at least two sites, the site sum of `A` is the ring of the bonds `A ⊗ 1`. -/
theorem siteSum_eq_ringHamiltonian {L : ℕ} (hL : 2 ≤ L) (A : Matrix d d ℂ) :
    siteSum A L = ringHamiltonian (A ⊗ₖ (1 : Matrix d d ℂ)) L :=
  sum_congr rfl fun j _ ↦ siteOp_eq_bondOp_kronecker_one (ne_finRotate hL j) A

omit [Fintype d] in
theorem ringHamiltonian_add (B C : Matrix (d × d) (d × d) ℂ) (L : ℕ) :
    ringHamiltonian (B + C) L = ringHamiltonian B L + ringHamiltonian C L := by
  simp only [ringHamiltonian, bondOp_add, sum_add_distrib]

omit [Fintype d] in
theorem ringHamiltonian_smul (c : ℂ) (B : Matrix (d × d) (d × d) ℂ) (L : ℕ) :
    ringHamiltonian (c • B) L = c • ringHamiltonian B L := by
  simp only [ringHamiltonian, bondOp_smul, smul_sum]

/-- **Bond form of a reflection-positive ring**: on at least two sites,
`H_L = ∑ⱼ (h + o ⊗ 1)_{j,j+1}`. -/
theorem _root_.CertifiedGaps.RPRing.hamiltonian_eq_ringHamiltonian_bond {ι : Type} [Fintype ι]
    (R : RPRing d ι) {L : ℕ} (hL : 2 ≤ L) :
    R.hamiltonian L = ringHamiltonian (R.bondMatrix + R.oc ⊗ₖ (1 : Matrix d d ℂ)) L := by
  rw [R.hamiltonian_eq_ringHamiltonian, siteSum_eq_ringHamiltonian hL, ringHamiltonian_add]

end BondForm

/-! ### The integer bond matrix at `g = 1/4`, `h = 1/20` -/

/-- The eigenvalue `±1` of `Z` as an integer. -/
def zInt (a : Fin 2) : ℤ := if a = 0 then 1 else -1

/-- The integer two-site matrix `-20 Z⊗Z - (5 X + Z)⊗1`, twenty times the bond of the Ising
ring at `g = 1/4`, `h = 1/20` with the on-site term on the first site. -/
def bondZ : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℤ :=
  of fun p q ↦ (if p = q then -20 * zInt p.1 * zInt p.2 - zInt p.1 else 0) +
    (if p.1 ≠ q.1 ∧ p.2 = q.2 then -5 else 0)

/-- The model at `g = 1/4`, `h = 1/20`. -/
noncomputable abbrev model : RPRing (Fin 2) (Fin 1) := IsingLongitudinal.model (1 / 4) (1 / 20)

/-- The bond matrix `bondZ` with complex entries. -/
def bondC : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := bondZ.map (↑)

theorem bondC_eq :
    bondC = (20 : ℂ) • (model.bondMatrix + model.oc ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℂ)) := by
  have hD : model.Dc 0 = model.Cc 0 := RPRing.Dc_eq_of_refl _ rfl 0
  have hC : model.Cc 0 = pauliZ.map (↑) := rfl
  ext ⟨a, b⟩ ⟨c, e⟩
  simp only [bondC, bondZ, map_apply, of_apply, Matrix.smul_apply, Matrix.add_apply,
    RPRing.bondMatrix, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, hD, hC,
    Matrix.neg_apply, kroneckerMap_apply, model_oc_apply, one_apply, smul_eq_mul]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases e <;>
    norm_num [zInt, zR, pauliZ]

/-- The complex bond matrix has real entries. -/
theorem bondC_im (p q : Fin 2 × Fin 2) : (bondC p q).im = 0 := by
  simp [bondC]

/-- **The Ising ring as a ring of integer bonds**: `∑ⱼ (bondZ)_{j,j+1} = 20 H_L` for `L ≥ 2`. -/
theorem ringHamiltonian_bondC {L : ℕ} (hL : 2 ≤ L) :
    ringHamiltonian bondC L = (20 : ℂ) • model.hamiltonian L := by
  rw [bondC_eq, ringHamiltonian_smul, ← model.hamiltonian_eq_ringHamiltonian_bond hL]

/-- The Hamiltonian is one twentieth of the ring of integer bonds. -/
theorem hamiltonian_eq_smul {L : ℕ} (hL : 2 ≤ L) :
    model.hamiltonian L = ((1 / 20 : ℝ) : ℂ) • ringHamiltonian bondC L := by
  rw [ringHamiltonian_bondC hL, smul_smul]
  norm_num

/-! ### Entries of the Hamiltonian in the `Z` basis -/

section Entries

variable {L : ℕ} (g h : ℝ)

/-- The real matrix of the Ising ring in the `Z` basis: the classical energy on the diagonal
and `-g` for each single spin flip. -/
noncomputable def realH (σ τ : Fin L → Fin 2) : ℝ :=
  (if σ = τ then diagE h σ else 0) - g * ∑ j : Fin L, if flipAt j σ = τ then 1 else 0

theorem hamiltonian_apply (σ τ : Fin L → Fin 2) :
    (IsingLongitudinal.model g h).hamiltonian L σ τ = (realH g h σ τ : ℂ) := by
  have h1 := hamiltonian_mulVec_apply g h (Pi.single τ (1 : ℂ)) σ
  rw [mulVec_single_one] at h1
  rw [show (IsingLongitudinal.model g h).hamiltonian L σ τ =
    ((IsingLongitudinal.model g h).hamiltonian L).col τ σ from rfl, h1, realH]
  simp only [Pi.single_apply]
  push_cast
  congr 1
  · split_ifs <;> simp
  · congr 1
    exact sum_congr rfl fun j _ ↦ by split_ifs <;> simp

theorem flipAt_eq_iff (j : Fin L) (σ τ : Fin L → Fin 2) : flipAt j σ = τ ↔ flipAt j τ = σ :=
  ⟨fun e ↦ by rw [← e, flipAt_flipAt], fun e ↦ by rw [← e, flipAt_flipAt]⟩

theorem realH_symm (σ τ : Fin L → Fin 2) : realH g h σ τ = realH g h τ σ := by
  simp only [realH, flipAt_eq_iff _ σ τ]
  by_cases e : σ = τ
  · subst e; rfl
  · simp [e, Ne.symm e]

theorem realH_offDiag_nonpos (hg : 0 ≤ g) {σ τ : Fin L → Fin 2} (e : σ ≠ τ) :
    realH g h σ τ ≤ 0 := by
  simp only [realH, e, ↓reduceIte, zero_sub, neg_nonpos]
  exact mul_nonneg hg (sum_nonneg fun j _ ↦ by split_ifs <;> norm_num)

/-- The real matrix on a real vector is the Hamiltonian on its complex cast. -/
theorem sum_realH_mul (v : (Fin L → Fin 2) → ℝ) (σ : Fin L → Fin 2) :
    ((∑ τ, realH g h σ τ * v τ : ℝ) : ℂ) =
      ((IsingLongitudinal.model g h).hamiltonian L *ᵥ fun τ ↦ (v τ : ℂ)) σ := by
  simp only [mulVec, dotProduct, hamiltonian_apply]
  push_cast
  rfl

/-- **Collatz–Wielandt for the Ising ring**: for `g ≥ 0`, a positive real vector `v` with
`ℓ v ≤ H v` entrywise bounds the quadratic form of `H_L` from below by `ℓ`. -/
theorem le_qform_of_mulVec (hg : 0 ≤ g) {ℓ : ℝ} (v : (Fin L → Fin 2) → ℝ) (hv : ∀ σ, 0 < v σ)
    (hℓ : ∀ σ, ℓ * v σ ≤ ∑ τ, realH g h σ τ * v τ) (x : (Fin L → Fin 2) → ℂ) :
    ℓ * nsq x ≤ qform ((IsingLongitudinal.model g h).hamiltonian L) x := by
  have hcw := CollatzWielandt.le_quadratic_complex (H := realH g h) (realH_symm g h)
    (fun σ τ e ↦ realH_offDiag_nonpos g h hg e) hv hℓ x
  have hn : ∑ i, Complex.normSq (x i) = nsq x := by
    rw [nsq_eq_sum]
    exact sum_congr rfl fun i _ ↦ by rw [Complex.sq_norm]
  have hq : (∑ i, ∑ j, (realH g h i j : ℂ) * (starRingEnd ℂ (x i)) * x j).re =
      qform ((IsingLongitudinal.model g h).hamiltonian L) x := by
    simp only [qform, dotProduct, mulVec, Pi.star_apply, mul_sum, hamiltonian_apply]
    congr 1
    refine sum_congr rfl fun i _ ↦ sum_congr rfl fun j _ ↦ ?_
    simp only [RCLike.star_def]
    ring
  rw [hn, hq] at hcw
  exact hcw

/-- A lower bound on the quadratic form is a lower bound on every eigenvalue. -/
theorem eigenvalues_ge_of_le_qform {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ}
    (hH : H.IsHermitian) {ℓ : ℝ} (hq : ∀ x, ℓ * nsq x ≤ qform H x) (m : n) :
    ℓ ≤ hH.eigenvalues m := by
  have hx := hq (eigU hH *ᵥ Pi.single m 1)
  rw [qform_eigU, nsq_eigU, nsq_eq_sum] at hx
  simpa [Pi.single_apply, apply_ite] using hx

/-- **Collatz–Wielandt lower bound on the spectrum of the Ising ring.** -/
theorem spectrum_ge_of_mulVec (hg : 0 ≤ g) {ℓ : ℝ} (v : (Fin L → Fin 2) → ℝ)
    (hv : ∀ σ, 0 < v σ) (hℓ : ∀ σ, ℓ * v σ ≤ ∑ τ, realH g h σ τ * v τ) (m : Fin L → Fin 2) :
    ℓ ≤ (IsingLongitudinal.model g h).spectrum L m :=
  eigenvalues_ge_of_le_qform _ (le_qform_of_mulVec g h hg v hv hℓ) m

end Entries

/-! ### The kernel check at `g = 1/4`, `h = 1/20` -/

/-- `20 (H x)(s)` for an integer vector `x` indexed by the configuration index `s < 2 ^ L`
(bit `j` of `s` is the spin at site `j`): the integer classical energy
`SeedKernel.Ising.diagonal L s = 20 E(s)` on the diagonal and `-5` for each spin flip. -/
def applyHL (L : ℕ) (x : ℕ → ℤ) (s : ℕ) : ℤ :=
  diagonal L s * x s - 5 * (List.range L).foldl (fun a j ↦ a + x (s ^^^ (1 <<< j))) 0

/-- `applyHL` is twenty times the real matrix of the Ising ring on the vector `x ∘ encode`. -/
theorem applyHL_encode {L : ℕ} (x : ℕ → ℤ) (σ : Fin L → Fin 2) :
    ((applyHL L x (encode σ) : ℤ) : ℝ) =
      20 * ∑ τ, realH (1 / 4) (1 / 20) σ τ * ((x (encode τ) : ℤ) : ℝ) := by
  have h2 := sum_realH_mul (1 / 4) (1 / 20) (fun τ ↦ ((x (encode τ) : ℤ) : ℝ)) σ
  rw [hamiltonian_mulVec_apply] at h2
  have h3 : ∑ τ, realH (1 / 4) (1 / 20) σ τ * ((x (encode τ) : ℤ) : ℝ) =
      diagE (1 / 20) σ * ((x (encode σ) : ℤ) : ℝ) -
        (1 / 4) * ∑ j, ((x (encode (flipAt j σ)) : ℤ) : ℝ) := by
    exact_mod_cast h2
  rw [h3, applyHL, foldl_add_eq_sum, zero_add,
    ← Fin.sum_univ_eq_sum_range (fun j ↦ x (encode σ ^^^ (1 <<< j)))]
  simp only [← encode_flipAt]
  push_cast
  rw [diagonal_encode]
  ring

/-- The entrywise Collatz–Wielandt inequality for the integer vector `v` (a list of `2 ^ L`
entries, indexed by the configuration index): every entry is positive and
`lam · v(s) ≤ den · (20 H v)(s)`. -/
def cwCheck (L : ℕ) (v : List ℤ) (lam den : ℤ) : Bool :=
  (List.range (2 ^ L)).all fun s ↦
    decide (0 < v.getD s 0) && decide (lam * v.getD s 0 ≤ den * applyHL L (v.getD · 0) s)

/-- **Collatz–Wielandt from the kernel check**: if `cwCheck L v lam den` holds with `den > 0`,
every eigenvalue of the Ising ring of `L` sites at `g = 1/4`, `h = 1/20` is at least
`lam / (20 den)`. -/
theorem spectrum_ge_of_cwCheck {L : ℕ} {v : List ℤ} {lam den : ℤ} (hden : 0 < den)
    (hc : cwCheck L v lam den = true) (m : Fin L → Fin 2) :
    (lam : ℝ) / (20 * den) ≤ model.spectrum L m := by
  have hall : ∀ σ : Fin L → Fin 2, 0 < v.getD (encode σ) 0 ∧
      lam * v.getD (encode σ) 0 ≤ den * applyHL L (v.getD · 0) (encode σ) := by
    intro σ
    have := List.all_eq_true.1 hc (encode σ) (List.mem_range.2 (encode_lt σ))
    simpa using this
  have hd : (0 : ℝ) < den := by exact_mod_cast hden
  refine spectrum_ge_of_mulVec (1 / 4) (1 / 20) (by norm_num)
    (fun σ ↦ ((v.getD (encode σ) 0 : ℤ) : ℝ)) (fun σ ↦ by exact_mod_cast (hall σ).1)
    (fun σ ↦ ?_) m
  have happ := applyHL_encode (v.getD · 0) σ
  have hle : (lam : ℝ) * (v.getD (encode σ) 0 : ℤ) ≤
      den * (applyHL L (v.getD · 0) (encode σ) : ℤ) := by
    exact_mod_cast (hall σ).2
  rw [happ] at hle
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  nlinarith

end CertifiedGroundStates.Ising
