/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.Certificate

/-!
# A fidelity certificate bounds the error of every observable

Let `φ` be a unit vector and `ψ ≠ 0` a vector whose weight outside `φ` is at most `w ‖ψ‖²`,
that is `‖ψ‖² - |⟨φ, ψ⟩|² ≤ w ‖ψ‖²`. Let `O` be any matrix with `‖O x‖ ≤ c ‖x‖`. Then

  `|⟨ψ, O ψ⟩ / ‖ψ‖² - ⟨φ, O φ⟩| ≤ 2 c √w + 2 c w`

(`abs_expectation_sub_le`). The proof splits `ψ = a φ + χ` with `a = ⟨φ, ψ⟩` and `χ ⟂ φ`, so
that `‖χ‖² = ‖ψ‖² - |a|²`, expands the sesquilinear form, and bounds each of the four terms by
the Cauchy–Schwarz inequality.

For a Hermitian `H` and `φ` its eigenvector of level `m₀`, the weight `|⟨φ, ψ⟩|²` is
`eigWeight hH ψ m₀` (`observable_bound`), and the weight bound is the last conclusion of
`CertifiedGroundStates.certificate` (`certificate_observable`): a variational state with a small
certified
energy variance reproduces every ground-state expectation value, with an explicit error.
-/

open Matrix Finset

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

section Vectors

variable {n : Type*} [Fintype n]

/-- `⟨x, x⟩` is the real number `‖x‖²`. -/
theorem star_dotProduct_self (x : n → ℂ) : star x ⬝ᵥ x = (nsq x : ℂ) := by
  rw [nsq_eq_sum]
  simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum, Complex.ofReal_pow]
  refine sum_congr rfl fun i _ ↦ ?_
  rw [RCLike.star_def, Complex.conj_mul']

/-- The Cauchy–Schwarz inequality for the plain dot product. -/
theorem norm_star_dotProduct_le (x z : n → ℂ) :
    ‖star x ⬝ᵥ z‖ ≤ Real.sqrt (nsq x) * Real.sqrt (nsq z) := by
  rw [nsq_eq_sum, nsq_eq_sum]
  calc ‖star x ⬝ᵥ z‖ ≤ ∑ i, ‖x i‖ * ‖z i‖ := by
        refine (norm_sum_le _ _).trans (le_of_eq (sum_congr rfl fun i _ ↦ ?_))
        rw [Pi.star_apply, norm_mul, norm_star]
    _ ≤ _ := Real.sum_mul_le_sqrt_mul_sqrt _ _ _

variable {O : Matrix n n ℂ} {c : ℝ}

/-- A matrix of operator norm at most `c` has a sesquilinear form bounded by `c ‖x‖ ‖y‖`. -/
theorem norm_form_le (hc : 0 ≤ c) (hO : ∀ x, nsq (O *ᵥ x) ≤ c ^ 2 * nsq x) (x y : n → ℂ) :
    ‖star x ⬝ᵥ (O *ᵥ y)‖ ≤ c * (Real.sqrt (nsq x) * Real.sqrt (nsq y)) := by
  have h1 : Real.sqrt (nsq (O *ᵥ y)) ≤ c * Real.sqrt (nsq y) := by
    rw [← Real.sqrt_sq hc, ← Real.sqrt_mul (sq_nonneg c)]
    exact Real.sqrt_le_sqrt (hO y)
  calc ‖star x ⬝ᵥ (O *ᵥ y)‖ ≤ Real.sqrt (nsq x) * Real.sqrt (nsq (O *ᵥ y)) :=
        norm_star_dotProduct_le _ _
    _ ≤ Real.sqrt (nsq x) * (c * Real.sqrt (nsq y)) :=
        mul_le_mul_of_nonneg_left h1 (Real.sqrt_nonneg _)
    _ = _ := by ring

/-- **Observable bound, vector form.** If the weight of `ψ` outside the unit vector `φ` is at
most `w ‖ψ‖²` and `‖O x‖ ≤ c ‖x‖`, the expectation values of `O` in `ψ` and in `φ` differ by at
most `2 c √w + 2 c w`. -/
theorem abs_expectation_sub_le {φ ψ : n → ℂ} {w : ℝ} (hφ : nsq φ = 1) (hψ : 0 < nsq ψ)
    (hw : nsq ψ - ‖star φ ⬝ᵥ ψ‖ ^ 2 ≤ w * nsq ψ) (hc : 0 ≤ c)
    (hO : ∀ x, nsq (O *ᵥ x) ≤ c ^ 2 * nsq x) :
    |qform O ψ / nsq ψ - qform O φ| ≤ 2 * c * Real.sqrt w + 2 * c * w := by
  set a : ℂ := star φ ⬝ᵥ ψ with ha
  set χ : n → ℂ := ψ - a • φ with hχ
  set N := nsq ψ with hN
  have hφφ : star φ ⬝ᵥ φ = 1 := by rw [star_dotProduct_self, hφ, Complex.ofReal_one]
  have hψeq : ψ = a • φ + χ := by rw [hχ]; abel
  -- `χ` is orthogonal to `φ`.
  have hφχ : star φ ⬝ᵥ χ = 0 := by
    rw [hχ, dotProduct_sub, dotProduct_smul, hφφ, smul_eq_mul, mul_one, ← ha, sub_self]
  have hχφ : star χ ⬝ᵥ φ = 0 := by
    rw [star_dotProduct, hφχ, star_zero]
  have haa : (starRingEnd ℂ) a * a = ((‖a‖ ^ 2 : ℝ) : ℂ) := by
    rw [Complex.conj_mul']; push_cast; rfl
  -- Pythagoras: `‖ψ‖² = |a|² + ‖χ‖²`.
  have hpyth : N = ‖a‖ ^ 2 + nsq χ := by
    have h : ((N : ℝ) : ℂ) = ((‖a‖ ^ 2 + nsq χ : ℝ) : ℂ) := by
      rw [hN, ← star_dotProduct_self ψ]
      conv_lhs => rw [hψeq]
      simp only [star_add, star_smul, add_dotProduct, dotProduct_add, smul_dotProduct,
        dotProduct_smul, hφφ, hφχ, hχφ, star_dotProduct_self χ, smul_eq_mul, RCLike.star_def]
      push_cast
      rw [← Complex.ofReal_pow, ← haa]; ring
    exact_mod_cast h
  have hχN : nsq χ ≤ w * N := by linarith
  have hw0 : 0 ≤ w := by
    by_contra h
    have : w * N < 0 := mul_neg_of_neg_of_pos (not_le.mp h) hψ
    linarith [nsq_nonneg χ]
  have haN : ‖a‖ ≤ Real.sqrt N := by
    rw [← Real.sqrt_sq (norm_nonneg a)]
    exact Real.sqrt_le_sqrt (by linarith [nsq_nonneg χ])
  have hsχ : Real.sqrt (nsq χ) ≤ Real.sqrt w * Real.sqrt N := by
    rw [← Real.sqrt_mul hw0]; exact Real.sqrt_le_sqrt hχN
  -- The sesquilinear form and its expansion.
  set B : (n → ℂ) → (n → ℂ) → ℂ := fun x y ↦ star x ⬝ᵥ (O *ᵥ y) with hB
  have hBle : ∀ x y, ‖B x y‖ ≤ c * (Real.sqrt (nsq x) * Real.sqrt (nsq y)) :=
    norm_form_le hc hO
  have hexp : B ψ ψ - (N : ℂ) * B φ φ =
      -((nsq χ : ℝ) : ℂ) * B φ φ + (starRingEnd ℂ) a * B φ χ + a * B χ φ + B χ χ := by
    have h1 : B ψ ψ = (starRingEnd ℂ) a * a * B φ φ + (starRingEnd ℂ) a * B φ χ + a * B χ φ
        + B χ χ := by
      simp only [hB]
      conv_lhs => rw [hψeq]
      simp only [star_add, star_smul, add_dotProduct, dotProduct_add, smul_dotProduct,
        dotProduct_smul, mulVec_add, mulVec_smul, smul_eq_mul, RCLike.star_def]
      ring
    rw [h1, haa, hpyth]; push_cast; ring
  have hsφ : Real.sqrt (nsq φ) = 1 := by rw [hφ, Real.sqrt_one]
  set s := Real.sqrt (nsq χ) with hs
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hss : s * s = nsq χ := Real.mul_self_sqrt (nsq_nonneg χ)
  have hNN : Real.sqrt N * Real.sqrt N = N := Real.mul_self_sqrt hψ.le
  have hsw : Real.sqrt w * Real.sqrt w = w := Real.mul_self_sqrt hw0
  have hD : ‖B ψ ψ - (N : ℂ) * B φ φ‖ ≤ (2 * c * Real.sqrt w + 2 * c * w) * N := by
    have b1 : ‖-((nsq χ : ℝ) : ℂ) * B φ φ‖ ≤ nsq χ * c := by
      rw [norm_mul, norm_neg, Complex.norm_real, Real.norm_of_nonneg (nsq_nonneg χ)]
      have := hBle φ φ
      rw [hsφ, mul_one, mul_one] at this
      exact mul_le_mul_of_nonneg_left this (nsq_nonneg χ)
    have b2 : ‖(starRingEnd ℂ) a * B φ χ‖ ≤ Real.sqrt N * (c * s) := by
      rw [norm_mul, RCLike.norm_conj]
      have := hBle φ χ
      rw [hsφ, one_mul] at this
      exact mul_le_mul haN this (norm_nonneg _) (Real.sqrt_nonneg _)
    have b3 : ‖a * B χ φ‖ ≤ Real.sqrt N * (c * s) := by
      rw [norm_mul]
      have := hBle χ φ
      rw [hsφ, mul_one] at this
      exact mul_le_mul haN this (norm_nonneg _) (Real.sqrt_nonneg _)
    have b4 : ‖B χ χ‖ ≤ c * nsq χ := by
      have := hBle χ χ
      rwa [hss] at this
    have hcross : Real.sqrt N * (c * s) ≤ c * Real.sqrt w * N := by
      calc Real.sqrt N * (c * s) ≤ Real.sqrt N * (c * (Real.sqrt w * Real.sqrt N)) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hsχ hc) (Real.sqrt_nonneg _)
        _ = c * Real.sqrt w * (Real.sqrt N * Real.sqrt N) := by ring
        _ = _ := by rw [hNN]
    have hχc : c * nsq χ ≤ c * (w * N) := mul_le_mul_of_nonneg_left hχN hc
    rw [hexp]
    calc _ ≤ ‖-((nsq χ : ℝ) : ℂ) * B φ φ‖ + ‖(starRingEnd ℂ) a * B φ χ‖ + ‖a * B χ φ‖
          + ‖B χ χ‖ := norm_add₄_le
      _ ≤ _ := by linarith
  have hre : qform O ψ / N - qform O φ = (B ψ ψ - (N : ℂ) * B φ φ).re / N := by
    have : (B ψ ψ - (N : ℂ) * B φ φ).re = qform O ψ - N * qform O φ := by
      simp [hB, qform]
    rw [this]; field_simp
  rw [hre, abs_div, abs_of_pos hψ, div_le_iff₀ hψ]
  exact (Complex.abs_re_le_norm _).trans hD

end Vectors

section Matrix

variable {n : Type*} [Fintype n] [DecidableEq n] {H : Matrix n n ℂ} (hH : H.IsHermitian)
  {O : Matrix n n ℂ} {ψ : n → ℂ} {c w : ℝ}

/-- The eigenvector of level `m₀` is a unit vector. -/
theorem nsq_eigU_single (m₀ : n) : nsq (eigU hH *ᵥ Pi.single m₀ (1 : ℂ)) = 1 := by
  rw [nsq_eigU, nsq_eq_sum, sum_eq_single m₀ (fun i _ hi ↦ by simp [hi]) (by simp)]
  simp

/-- The weight on level `m₀` is the squared overlap with its eigenvector. -/
theorem norm_sq_star_eigU_single_dotProduct (ψ : n → ℂ) (m₀ : n) :
    ‖star (eigU hH *ᵥ Pi.single m₀ (1 : ℂ)) ⬝ᵥ ψ‖ ^ 2 = eigWeight hH ψ m₀ := by
  rw [eigWeight, star_mulVec, ← dotProduct_mulVec]
  simp

/-- **Observable bound.** `H` Hermitian, `φ` its unit eigenvector of level `m₀`, `ψ ≠ 0` with
weight at most `w ‖ψ‖²` outside `φ`, and `O` any matrix with `‖O x‖ ≤ c ‖x‖`. Then the
expectation values of `O` in `ψ` and in `φ` differ by at most `2 c √w + 2 c w`. -/
theorem observable_bound {m₀ : n} (hψ : 0 < nsq ψ)
    (hw : nsq ψ - eigWeight hH ψ m₀ ≤ w * nsq ψ) (hc : 0 ≤ c)
    (hO : ∀ x, nsq (O *ᵥ x) ≤ c ^ 2 * nsq x) :
    |qform O ψ / nsq ψ - qform O (eigU hH *ᵥ Pi.single m₀ 1)| ≤
      2 * c * Real.sqrt w + 2 * c * w :=
  abs_expectation_sub_le (nsq_eigU_single hH m₀) hψ
    (by rwa [norm_sq_star_eigU_single_dotProduct]) hc hO

variable {Δ ℓ t e_lo e_hi V : ℝ}

/-- **Variational certificate with observables.** Under the hypotheses of
`CertifiedGroundStates.certificate`, the ground level `m₀` moreover satisfies: every observable `O`
with
`‖O x‖ ≤ c ‖x‖` has ground-state expectation within `2 c √w + 2 c w` of its expectation in `ψ`,
where `w = V / (Δ (Δ - t))` is the certified weight outside the ground state. -/
theorem certificate_observable (hψ : 0 < nsq ψ) (hΔ : 0 < Δ) (hgap : GapGT hH.eigenvalues Δ)
    (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m)
    (hlo : e_lo * nsq ψ ≤ qform H ψ) (hhi : qform H ψ ≤ e_hi * nsq ψ)
    (hV : nsq (H *ᵥ ψ) * nsq ψ - qform H ψ ^ 2 ≤ V * nsq ψ ^ 2)
    (ht : e_hi - ℓ ≤ t) (htΔ : t < Δ) :
    ∃ m₀, (∀ m, hH.eigenvalues m₀ ≤ hH.eigenvalues m) ∧
      e_lo - V / (Δ - t) ≤ hH.eigenvalues m₀ ∧ hH.eigenvalues m₀ ≤ e_hi ∧
      nsq ψ - eigWeight hH ψ m₀ ≤ V / (Δ * (Δ - t)) * nsq ψ ∧
      ∀ (O : Matrix n n ℂ) (c : ℝ), 0 ≤ c → (∀ x, nsq (O *ᵥ x) ≤ c ^ 2 * nsq x) →
        |qform O ψ / nsq ψ - qform O (eigU hH *ᵥ Pi.single m₀ 1)| ≤
          2 * c * Real.sqrt (V / (Δ * (Δ - t))) + 2 * c * (V / (Δ * (Δ - t))) := by
  obtain ⟨m₀, h1, h2, h3, h4⟩ := certificate hH hψ hΔ hgap hℓ hlo hhi hV ht htΔ
  exact ⟨m₀, h1, h2, h3, h4, fun O c hc hO ↦ observable_bound hH hψ h4 hc hO⟩

end Matrix

end CertifiedGroundStates
