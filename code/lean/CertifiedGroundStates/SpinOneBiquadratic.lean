/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.GapStability
import CertifiedGroundStates.SpinOne
import CertifiedGroundStates.SpinOneGap
import CertifiedGroundStates.SpinOneObservable
import Leaderboard.Models.BilinearBiquadratic
import CertifiedGaps.Ring.EnergyBound

/-!
# The biquadratic bond energy in the ground state of the spin-1 Heisenberg ring

Let `X = S · S` be the spin-1 exchange, `H_L = ∑ⱼ Xⱼ,ⱼ₊₁` the Heisenberg ring (`hamiltonian L`)
and `B_L = ∑ⱼ Xⱼ,ⱼ₊₁²` the biquadratic operator (`biquadratic L`). This file bounds the
ground-state expectation `⟨B_L⟩` from above for every even length `L ≥ L₁`.

## Method

For `λ > 0` put `H^λ_L = H_L - λ B_L` (`perturbed lam L`), the ring of the bond `X - λ X²`
(`perturbed_eq_ringHamiltonian`). For a unit eigenvector `φ` of `H_L` with eigenvalue `E`,

  `E₀(H^λ_L) ≤ ⟨φ, H^λ_L φ⟩ = E - λ ⟨φ, B_L φ⟩`,  so  `⟨φ, B_L φ⟩ ≤ (E - E₀(H^λ_L)) / λ`.

* **Reflection positivity** (`model`, `model_bondMatrix`, `model_hamiltonian`). With the real
  antisymmetric generators `G_α = i S^α` and the real symmetric quadrupoles `Q_{αβ}`,
  `X² = -½ X + ∑ Q_{αβ} ⊗ Q_{αβ}`
  (`Leaderboard.Models.BilinearBiquadratic.sum_quadrupole_kronecker`), so

  `-(X - λ X²) = (1 + λ/2) ∑_α G_α ⊗ G_α + λ ∑_{αβ} Q_{αβ} ⊗ Q_{αβ}`,

  and both weights are nonnegative for `λ ≥ 0`. Hence `H^λ` is a reflection-positive ring and
  its ground energy per site increases along even lengths (`mul_le_perturbedSpectrum`).
* **Bond bounds** (`le_qform_biquadratic`, `qform_biquadratic_le`,
  `abs_qform_biquadratic_sub_le`): `X` has the eigenvalues `1, -1, -2`, so `1 ≤ X² ≤ 4` and
  `L ≤ B_L ≤ 4 L`, that is `|B_L - 5L/2| ≤ 3L/2`.
* **The bound** (`biquadratic_upper`): if `E ≤ u L` and every eigenvalue of `H^λ_{L₁}` is at
  least `a`, then `⟨φ, B_L φ⟩ ≤ (u - a / L₁) / λ · L` for even `L ≥ L₁`.
* **The lower bound at `L₁`** (`perturbedSpectrum_ge_of_certificate`): `-λ B_L` lies between
  `-4 λ L` and `-λ L`, so by `CertifiedGroundStates.gapGT_add` a gap `Δ` of `H_L` gives the gap
  `Δ' = Δ - 3 λ L` of `H^λ_L`, and a lower bound `ℓ` on the spectrum of `H_L` gives
  `ℓ - 4 λ L` on that of `H^λ_L`. With a trial vector `ψ` for `H^λ_L` (energy in
  `[e_lo, e_hi]`, variance at most `V`) and `e_hi - (ℓ - 4 λ L) ≤ t < Δ'`, the variational
  certificate gives `e_lo - V / (Δ' - t)` as a lower bound on the spectrum of `H^λ_L`.
  `perturbedSpectrum_ge_of_seed` is the case `Δ = 3/20` of the seed at 56 sites, and
  `biquadratic_upper_of_seed` assembles the two steps.
-/

open Matrix Real
open scoped Kronecker

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOne CertifiedGaps.SpinOneHeisenberg
open Leaderboard Leaderboard.Models.BilinearBiquadratic

/-- The eigenvalues of a Hermitian matrix depend only on the matrix. -/
theorem eigenvalues_congr {n : Type*} [Fintype n] [DecidableEq n] {A B : Matrix n n ℂ}
    (h : A = B) (hA : A.IsHermitian) (hB : B.IsHermitian) : hA.eigenvalues = hB.eigenvalues := by
  subst h
  rfl

/-- `Spectral.qform_smul_left` with the coercion `ℝ → ℂ`. -/
theorem qform_ofReal_smul {n : Type*} [Fintype n] (r : ℝ) (A : Matrix n n ℂ) (x : n → ℂ) :
    qform ((r : ℂ) • A) x = r * qform A x :=
  qform_smul_left r A x

/-! ### The operators -/

/-- The biquadratic operator `B_L = ∑ⱼ (Sⱼ · Sⱼ₊₁)²` on the ring of `L` sites. -/
def biquadratic (L : ℕ) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  ringHamiltonian (exchange * exchange) L

/-- The bond `X - λ X²` of the perturbed ring. -/
noncomputable def perturbedBond (lam : ℝ) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  exchange - (lam : ℂ) • (exchange * exchange)

/-- The perturbed ring `H^λ_L = H_L - λ B_L`. -/
noncomputable def perturbed (lam : ℝ) (L : ℕ) : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ :=
  hamiltonian L - (lam : ℂ) • biquadratic L

/-- The square of the exchange is Hermitian. -/
theorem exchange_sq_isHermitian : (exchange * exchange).IsHermitian := by
  rw [IsHermitian, conjTranspose_mul, exchange_isHermitian.eq]

/-- The bond `X - λ X²` is Hermitian. -/
theorem perturbedBond_isHermitian (lam : ℝ) : (perturbedBond lam).IsHermitian :=
  exchange_isHermitian.sub (exchange_sq_isHermitian.smul (Complex.conj_ofReal lam))

/-- `B_L` is the sum of the squares of the bond operators of the ring. -/
theorem biquadratic_eq_sum_mul {L : ℕ} (hL : 2 ≤ L) :
    biquadratic L = ∑ j : Fin L,
      bondOp j (finRotate L j) exchange * bondOp j (finRotate L j) exchange := by
  rw [biquadratic, ringHamiltonian]
  exact Finset.sum_congr rfl fun j _ ↦ (bondOp_mul (ne_finRotate hL j) _ _).symm

/-- `B_L` is Hermitian. -/
theorem biquadratic_isHermitian (L : ℕ) : (biquadratic L).IsHermitian :=
  ringHamiltonian_isHermitian exchange_sq_isHermitian L

/-- The perturbed ring is the ring of the bond `X - λ X²`. -/
theorem perturbed_eq_ringHamiltonian (lam : ℝ) (L : ℕ) :
    perturbed lam L = ringHamiltonian (perturbedBond lam) L := by
  simp only [perturbed, hamiltonian, biquadratic, ringHamiltonian, perturbedBond, bondOp_sub,
    bondOp_smul, Finset.sum_sub_distrib, Finset.smul_sum]

/-- The perturbed ring is Hermitian. -/
theorem perturbed_isHermitian (lam : ℝ) (L : ℕ) : (perturbed lam L).IsHermitian := by
  rw [perturbed_eq_ringHamiltonian]
  exact ringHamiltonian_isHermitian (perturbedBond_isHermitian lam) L

/-- The spectrum of the perturbed ring `H^λ_L`, with multiplicity. -/
noncomputable def perturbedSpectrum (lam : ℝ) (L : ℕ) : (Fin L → Fin 3) → ℝ :=
  (perturbed_isHermitian lam L).eigenvalues

/-- The quadratic form of the perturbed ring. -/
theorem qform_perturbed (lam : ℝ) (L : ℕ) (x : (Fin L → Fin 3) → ℂ) :
    qform (perturbed lam L) x = qform (hamiltonian L) x - lam * qform (biquadratic L) x := by
  rw [perturbed, qform_sub_left, qform_ofReal_smul]

/-! ### Reflection positivity and monotonicity of the energy per site -/

/-- The perturbed chain `X - λ X²` as a reflection-positive ring, with the bond factors
`√(1 + λ/2) G_α` and `√λ Q_{αβ}`. -/
noncomputable def model (lam : ℝ) : RPRing (Fin 3) (Fin 3 ⊕ Fin 3 × Fin 3) where
  C := Sum.elim (fun α ↦ √(1 + lam / 2) • G α) fun p ↦ √lam • quadrupole p
  o := 0
  C_symm := by
    rintro (α | p)
    · right; simp [transpose_smul, G_transpose]
    · left; simp [transpose_smul, quadrupole_transpose]
  o_symm := transpose_zero

/-- For `λ ≥ 0` the bond of `model lam` is `X - λ X²`. -/
theorem model_bondMatrix {lam : ℝ} (hlam : 0 ≤ lam) :
    (model lam).bondMatrix = perturbedBond lam := by
  have key : ∀ {w : ℝ} (A : Matrix (Fin 3) (Fin 3) ℝ), 0 ≤ w →
      (√w • A).map ((↑) : ℝ → ℂ) ⊗ₖ (√w • A).map ((↑) : ℝ → ℂ) =
        (w : ℂ) • (A.map ((↑) : ℝ → ℂ) ⊗ₖ A.map ((↑) : ℝ → ℂ)) := by
    intro w A hw
    ext p p'
    have hw' : ((√w : ℝ) : ℂ) * (√w : ℝ) = (w : ℂ) := by
      rw [← Complex.ofReal_mul, Real.mul_self_sqrt hw]
    simp only [kroneckerMap_apply, map_apply, Matrix.smul_apply, smul_eq_mul, Complex.ofReal_mul]
    rw [← hw']
    ring
  have hG : ∀ α, (model lam).Cc (Sum.inl α) ⊗ₖ (model lam).Dc (Sum.inl α) =
      ((1 + lam / 2 : ℝ) : ℂ) • -(S α ⊗ₖ S α) := fun α ↦ by
    rw [RPRing.Dc_eq_of_refl _ rfl, ← map_G_kronecker]
    exact key (G α) (by linarith)
  have hQ : ∀ p, (model lam).Cc (Sum.inr p) ⊗ₖ (model lam).Dc (Sum.inr p) =
      (lam : ℂ) • ((quadrupole p).map ((↑) : ℝ → ℂ) ⊗ₖ (quadrupole p).map ((↑) : ℝ → ℂ)) :=
    fun p ↦ by
      rw [RPRing.Dc_eq_of_refl _ rfl]
      exact key (quadrupole p) hlam
  rw [RPRing.bondMatrix, Fintype.sum_sum_type, Finset.sum_congr rfl fun α _ ↦ hG α,
    Finset.sum_congr rfl fun p _ ↦ hQ p, ← Finset.smul_sum, ← Finset.smul_sum,
    sum_quadrupole_kronecker, Finset.sum_neg_distrib, ← exchange, perturbedBond]
  ext p p'
  simp only [Matrix.neg_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply,
    smul_eq_mul]
  push_cast
  ring

/-- The ring `model lam` has no on-site term. -/
theorem model_oc (lam : ℝ) : (model lam).oc = 0 := by ext; simp [RPRing.oc, model]

/-- For `λ ≥ 0` the Hamiltonian of `model lam` is the perturbed ring `H_L - λ B_L`. -/
theorem model_hamiltonian {lam : ℝ} (hlam : 0 ≤ lam) (L : ℕ) :
    (model lam).hamiltonian L = perturbed lam L := by
  rw [RPRing.hamiltonian_eq_ringHamiltonian, model_bondMatrix hlam, model_oc, siteSum_zero,
    add_zero, perturbed_eq_ringHamiltonian]

/-- For `λ ≥ 0` the spectrum of `model lam` is the spectrum of the perturbed ring. -/
theorem model_spectrum {lam : ℝ} (hlam : 0 ≤ lam) (L : ℕ) :
    (model lam).spectrum L = perturbedSpectrum lam L :=
  eigenvalues_congr (model_hamiltonian hlam L) _ _

/-- **Monotonicity of the energy per site of the perturbed ring.** For `λ ≥ 0` and even
`2 ≤ p ≤ L`, a lower bound `a` on the spectrum of `H^λ_p` gives the lower bound `(L / p) a` on
the spectrum of `H^λ_L`. -/
theorem mul_le_perturbedSpectrum {lam a : ℝ} {p L : ℕ} (hlam : 0 ≤ lam) (hp : 2 ≤ p)
    (hpL : p ≤ L) (hpe : Even p) (hLe : Even L) (ha : ∀ m, a ≤ perturbedSpectrum lam p m)
    (m : Fin L → Fin 3) : (L : ℝ) / p * a ≤ perturbedSpectrum lam L m := by
  rw [← model_spectrum hlam L]
  refine (model lam).mul_le_spectrum hp hpL hpe hLe (fun m' ↦ ?_) m
  rw [model_spectrum hlam p]
  exact ha m'

/-! ### Bounds on the biquadratic operator -/

/-- `(X² - 1)(X² - 4) = 0` on the integer matrix of the exchange. -/
theorem exchangeInt_sq_poly :
    (exchangeInt * exchangeInt - 1) * (exchangeInt * exchangeInt - 4) = 0 := by
  have h : (exchangeInt * exchangeInt - 1) * (exchangeInt * exchangeInt - 4) =
      (exchangeInt - 1) * ((exchangeInt + 1) * (exchangeInt + 2)) * (exchangeInt - 2) := by
    noncomm_ring
  rw [h, exchangeInt_poly, zero_mul]

/-- The polynomial identity `(X² - 1)(X² - 4) = 0` in the form of
`Spectral.qform_le_of_prod_eq_zero`. -/
theorem exchange_sq_poly :
    ([1, 4].map fun r : ℝ ↦
      exchange * exchange - (r : ℂ) • (1 : Matrix (Fin 3 × Fin 3) _ ℂ)).prod = 0 := by
  have h := congrArg (Int.castRingHom ℂ).mapMatrix exchangeInt_sq_poly
  rw [map_mul, map_sub, map_sub, map_mul, map_one, map_ofNat, map_zero,
    RingHom.mapMatrix_apply] at h
  rw [exchange_eq_map]
  convert h using 1
  simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, Matrix.mul_one]
  congr 2 <;> simp [ofNat_smul_eq_nsmul]

/-- `1 ≤ X²` on a bond. -/
theorem le_qform_exchange_sq (y : Fin 3 × Fin 3 → ℂ) :
    1 * nsq y ≤ qform (exchange * exchange) y :=
  le_qform_of_prod_eq_zero exchange_sq_isHermitian exchange_sq_poly
    (by intro r hr; simp only [List.mem_cons, List.not_mem_nil, or_false] at hr
        rcases hr with rfl | rfl <;> norm_num) y

/-- `X² ≤ 4` on a bond. -/
theorem qform_exchange_sq_le (y : Fin 3 × Fin 3 → ℂ) :
    qform (exchange * exchange) y ≤ 4 * nsq y :=
  qform_le_of_prod_eq_zero exchange_sq_isHermitian exchange_sq_poly
    (by intro r hr; simp only [List.mem_cons, List.not_mem_nil, or_false] at hr
        rcases hr with rfl | rfl <;> norm_num) y

variable {L : ℕ}

/-- `L ≤ B_L` on the ring of `L ≥ 2` sites. -/
theorem le_qform_biquadratic (hL : 2 ≤ L) (x : (Fin L → Fin 3) → ℂ) :
    (L : ℝ) * nsq x ≤ qform (biquadratic L) x := by
  have := le_qform_ringHamiltonian hL exchange_sq_isHermitian le_qform_exchange_sq x
  rwa [mul_one] at this

/-- `B_L ≤ 4 L` on the ring of `L ≥ 2` sites. -/
theorem qform_biquadratic_le (hL : 2 ≤ L) (x : (Fin L → Fin 3) → ℂ) :
    qform (biquadratic L) x ≤ 4 * L * nsq x := by
  have := qform_ringHamiltonian_le hL exchange_sq_isHermitian qform_exchange_sq_le x
  rwa [mul_comm (L : ℝ) 4] at this

/-- **Norm bound for the centered biquadratic operator**: `|B_L - 5L/2| ≤ 3L/2`. -/
theorem abs_qform_biquadratic_sub_le (hL : 2 ≤ L) (x : (Fin L → Fin 3) → ℂ) :
    |qform (biquadratic L - ((5 / 2 * L : ℝ) : ℂ) • 1) x| ≤ 3 / 2 * L * nsq x := by
  rw [qform_sub_left, qform_ofReal_smul, qform_one, abs_le]
  constructor <;> linarith [le_qform_biquadratic hL x, qform_biquadratic_le hL x]

/-! ### The upper bound on the biquadratic energy -/

/-- The level vector is a unit vector. -/
theorem nsq_levelVector (m₀ : Fin L → Fin 3) : nsq (levelVector L m₀) = 1 :=
  nsq_eigU_single _ m₀

/-- The energy of the level vector is its eigenvalue. -/
theorem qform_hamiltonian_levelVector (m₀ : Fin L → Fin 3) :
    qform (hamiltonian L) (levelVector L m₀) = spectrum L m₀ :=
  qform_eigU_single _ m₀

/-- **Upper bound on the biquadratic energy of an eigenvector.** Let `λ > 0`, let `L₁ ≤ L` be
even with `L₁ ≥ 2`, let every eigenvalue of the perturbed ring `H_{L₁} - λ B_{L₁}` be at least
`a`, and let the level `m₀` of `H_L` have energy at most `u L`. Then its unit eigenvector `φ`
satisfies `⟨φ, B_L φ⟩ ≤ (u - a / L₁) / λ · L`. -/
theorem biquadratic_upper {L₁ : ℕ} {lam u a : ℝ} (hlam : 0 < lam) (hL₁ : 2 ≤ L₁)
    (hL₁e : Even L₁) (hL : L₁ ≤ L) (hLe : Even L)
    (hlow : ∀ m, a ≤ perturbedSpectrum lam L₁ m)
    (m₀ : Fin L → Fin 3) (hup : spectrum L m₀ ≤ u * L) :
    qform (biquadratic L) (levelVector L m₀) ≤ (u - a / L₁) / lam * L := by
  have hvar := le_qform_of_le_eigenvalues (perturbed_isHermitian lam L)
    (mul_le_perturbedSpectrum hlam.le hL₁ hL hL₁e hLe hlow) (levelVector L m₀)
  rw [qform_perturbed, qform_hamiltonian_levelVector, nsq_levelVector, mul_one] at hvar
  rw [div_mul_eq_mul_div, le_div_iff₀ hlam]
  have e : (L : ℝ) / L₁ * a = a / L₁ * L := by ring
  linarith

/-- **Upper bound on the biquadratic energy of the ground state**: `biquadratic_upper` for a
lowest level `m₀`, with the upper bound `u L` on the ground energy stated for some level. -/
theorem biquadratic_upper_ground {L₁ : ℕ} {lam u a : ℝ} (hlam : 0 < lam) (hL₁ : 2 ≤ L₁)
    (hL₁e : Even L₁) (hL : L₁ ≤ L) (hLe : Even L) (hup : ∃ m, spectrum L m ≤ u * L)
    (hlow : ∀ m, a ≤ perturbedSpectrum lam L₁ m)
    (m₀ : Fin L → Fin 3) (hmin : ∀ m, spectrum L m₀ ≤ spectrum L m) :
    qform (biquadratic L) (levelVector L m₀) ≤ (u - a / L₁) / lam * L := by
  obtain ⟨m, hm⟩ := hup
  exact biquadratic_upper hlam hL₁ hL₁e hL hLe hlow m₀ ((hmin m).trans hm)

/-! ### The lower bound on the perturbed ring from a certificate -/

section Certificate

variable {lam Δ ℓ t e_lo e_hi V : ℝ} {ψ : (Fin L → Fin 3) → ℂ}

/-- `H_L + (-λ B_L)` is the perturbed ring. -/
theorem hamiltonian_add_neg (lam : ℝ) (L : ℕ) :
    hamiltonian L + -((lam : ℂ) • biquadratic L) = perturbed lam L :=
  (sub_eq_add_neg _ _).symm

/-- `-4 λ L ≤ -λ B_L` for `λ ≥ 0`. -/
theorem le_qform_neg_smul_biquadratic (hL : 2 ≤ L) (hlam : 0 ≤ lam)
    (x : (Fin L → Fin 3) → ℂ) :
    -(4 * lam * L) * nsq x ≤ qform (-((lam : ℂ) • biquadratic L)) x := by
  rw [qform_neg_left, qform_ofReal_smul]
  nlinarith [mul_le_mul_of_nonneg_left (qform_biquadratic_le hL x) hlam]

/-- `-λ B_L ≤ -λ L` for `λ ≥ 0`. -/
theorem qform_neg_smul_biquadratic_le (hL : 2 ≤ L) (hlam : 0 ≤ lam)
    (x : (Fin L → Fin 3) → ℂ) :
    qform (-((lam : ℂ) • biquadratic L)) x ≤ -(lam * L) * nsq x := by
  rw [qform_neg_left, qform_ofReal_smul]
  nlinarith [mul_le_mul_of_nonneg_left (le_qform_biquadratic hL x) hlam]

/-- **A priori bound for the perturbed ring**: a lower bound `ℓ` on the spectrum of `H_L` gives
the lower bound `ℓ - 4 λ L` on the spectrum of `H_L - λ B_L`. -/
theorem perturbedSpectrum_ge (hL : 2 ≤ L) (hlam : 0 ≤ lam) (hℓ : ∀ m, ℓ ≤ spectrum L m)
    (m : Fin L → Fin 3) : ℓ - 4 * lam * L ≤ perturbedSpectrum lam L m := by
  have hHP : (hamiltonian L + -((lam : ℂ) • biquadratic L)).IsHermitian := by
    rw [hamiltonian_add_neg]; exact perturbed_isHermitian lam L
  have h := le_eigenvalues_add (hamiltonian_isHermitian L) hHP
    (le_qform_neg_smul_biquadratic hL hlam) hℓ m
  rw [eigenvalues_congr (hamiltonian_add_neg lam L) hHP (perturbed_isHermitian lam L)] at h
  exact le_trans (by linarith) h

/-- **Gap of the perturbed ring**: a gap larger than `Δ` of `H_L` gives a gap larger than
`Δ - 3 λ L` of `H_L - λ B_L`. -/
theorem perturbed_gapGT (hL : 2 ≤ L) (hlam : 0 ≤ lam) (hgap : GapGT (spectrum L) Δ) :
    GapGT (perturbedSpectrum lam L) (Δ - 3 * lam * L) := by
  have hHP : (hamiltonian L + -((lam : ℂ) • biquadratic L)).IsHermitian := by
    rw [hamiltonian_add_neg]; exact perturbed_isHermitian lam L
  have h := gapGT_add (hamiltonian_isHermitian L) hHP (le_qform_neg_smul_biquadratic hL hlam)
    (qform_neg_smul_biquadratic_le hL hlam) hgap
  rw [eigenvalues_congr (hamiltonian_add_neg lam L) hHP (perturbed_isHermitian lam L)] at h
  have e : Δ - 3 * lam * L = Δ - (-(lam * L) - -(4 * lam * L)) := by ring
  rw [e]
  exact h

/-- **Lower bound on the perturbed ring from a variational certificate.** Let `H_L` have a gap
larger than `Δ` and spectrum at least `ℓ`, and let `ψ ≠ 0` be a trial vector of the perturbed
ring `H^λ_L = H_L - λ B_L`, `λ ≥ 0`, with energy in `[e_lo, e_hi]` and variance at most `V`. If

  `e_hi - (ℓ - 4 λ L) ≤ t < Δ - 3 λ L`,

every eigenvalue of `H^λ_L` is at least `e_lo - V / (Δ - 3 λ L - t)`. -/
theorem perturbedSpectrum_ge_of_certificate (hL : 2 ≤ L) (hlam : 0 ≤ lam)
    (hgap : GapGT (spectrum L) Δ) (hℓ : ∀ m, ℓ ≤ spectrum L m) (hψ : 0 < nsq ψ)
    (hlo : e_lo * nsq ψ ≤ qform (perturbed lam L) ψ)
    (hhi : qform (perturbed lam L) ψ ≤ e_hi * nsq ψ)
    (hV : nsq (perturbed lam L *ᵥ ψ) * nsq ψ - qform (perturbed lam L) ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - (ℓ - 4 * lam * L) ≤ t) (htΔ : t < Δ - 3 * lam * L) (m : Fin L → Fin 3) :
    e_lo - V / (Δ - 3 * lam * L - t) ≤ perturbedSpectrum lam L m := by
  have hℓ' := perturbedSpectrum_ge hL hlam hℓ
  -- `ℓ - 4 λ L ≤ e_hi`, so `0 ≤ t` and the perturbed gap `Δ - 3 λ L` is positive.
  have h0 : ℓ - 4 * lam * L ≤ e_hi :=
    le_of_mul_le_mul_right
      ((le_qform_of_le_eigenvalues (perturbed_isHermitian lam L) hℓ' ψ).trans hhi) hψ
  obtain ⟨m₀, hmin, hlow, -, -⟩ := CertifiedGroundStates.certificate (perturbed_isHermitian lam L)
    hψ
    (by linarith : 0 < Δ - 3 * lam * L) (perturbed_gapGT hL hlam hgap) hℓ' hlo hhi hV ht htΔ
  exact hlow.trans (hmin m)

/-- **Lower bound on the perturbed ring, conditional on the seed at 56 sites**:
`perturbedSpectrum_ge_of_certificate` with the gap `Δ = 3/20` of every even ring of `L ≥ 56`
sites. If `e_hi - (ℓ - 4 λ L) ≤ t < 3/20 - 3 λ L`, every eigenvalue of `H_L - λ B_L` is at least
`e_lo - V / (3/20 - 3 λ L - t)`. -/
theorem perturbedSpectrum_ge_of_seed
    (hseed : SeedBounds spectrum 56 (667 / 32) 83823633e-10 16132177e-9) (hL : 56 ≤ L)
    (hLe : Even L) (hlam : 0 ≤ lam) (hℓ : ∀ m, ℓ ≤ spectrum L m) (hψ : 0 < nsq ψ)
    (hlo : e_lo * nsq ψ ≤ qform (perturbed lam L) ψ)
    (hhi : qform (perturbed lam L) ψ ≤ e_hi * nsq ψ)
    (hV : nsq (perturbed lam L *ᵥ ψ) * nsq ψ - qform (perturbed lam L) ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - (ℓ - 4 * lam * L) ≤ t) (htΔ : t < 3 / 20 - 3 * lam * L)
    (m : Fin L → Fin 3) : e_lo - V / (3 / 20 - 3 * lam * L - t) ≤ perturbedSpectrum lam L m :=
  perturbedSpectrum_ge_of_certificate (by omega) hlam (gapGT_three_twentieths hseed hL hLe) hℓ hψ
    hlo hhi hV ht htΔ m

end Certificate

/-- **The biquadratic energy of the ground state of every long even ring, conditional on the
seed at 56 sites.** Let `L₁ ≥ 56` be even, `λ > 0`, `ℓ` a lower bound on the spectrum of
`H_{L₁}`, and `ψ ≠ 0` a trial vector of `H_{L₁} - λ B_{L₁}` with energy in `[e_lo, e_hi]` and
variance at most `V`, where `e_hi - (ℓ - 4 λ L₁) ≤ t < 3/20 - 3 λ L₁`. Then for every even
`L ≥ L₁` whose ground energy is at most `u L`, the ground state `φ` of `H_L` satisfies

  `⟨φ, B_L φ⟩ ≤ (u - (e_lo - V / (3/20 - 3 λ L₁ - t)) / L₁) / λ · L`. -/
theorem biquadratic_upper_of_seed {L₁ : ℕ} {lam u ℓ t e_lo e_hi V : ℝ}
    {ψ : (Fin L₁ → Fin 3) → ℂ}
    (hseed : SeedBounds spectrum 56 (667 / 32) 83823633e-10 16132177e-9) (hL₁ : 56 ≤ L₁)
    (hL₁e : Even L₁) (hlam : 0 < lam) (hℓ : ∀ m, ℓ ≤ spectrum L₁ m) (hψ : 0 < nsq ψ)
    (hlo : e_lo * nsq ψ ≤ qform (perturbed lam L₁) ψ)
    (hhi : qform (perturbed lam L₁) ψ ≤ e_hi * nsq ψ)
    (hV : nsq (perturbed lam L₁ *ᵥ ψ) * nsq ψ - qform (perturbed lam L₁) ψ ^ 2 ≤
      V * nsq ψ ^ 2)
    (ht : e_hi - (ℓ - 4 * lam * L₁) ≤ t) (htΔ : t < 3 / 20 - 3 * lam * L₁)
    (hL : L₁ ≤ L) (hLe : Even L) (hup : ∃ m, spectrum L m ≤ u * L)
    (m₀ : Fin L → Fin 3) (hmin : ∀ m, spectrum L m₀ ≤ spectrum L m) :
    qform (biquadratic L) (levelVector L m₀) ≤
      (u - (e_lo - V / (3 / 20 - 3 * lam * L₁ - t)) / L₁) / lam * L :=
  biquadratic_upper_ground hlam (by omega) hL₁e hL hLe hup
    (perturbedSpectrum_ge_of_seed hseed hL₁ hL₁e hlam.le hℓ hψ hlo hhi hV ht htΔ) m₀ hmin

end CertifiedGroundStates.SpinOneHeisenberg
