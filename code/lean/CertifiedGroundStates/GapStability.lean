/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGaps.Spectral.Counting
import CertifiedGaps.Spectral.OperatorBounds
import CertifiedGaps.PurityCriterion

/-!
# Stability of the spectrum and of the gap under a bounded perturbation

Let `H` and `P` be Hermitian matrices on a finite index type with
`lo ‖x‖² ≤ ⟨x, P x⟩ ≤ hi ‖x‖²` for every `x`. Then

* `le_eigenvalues_add`: a lower bound `ℓ` on the spectrum of `H` gives the lower bound `ℓ + lo`
  on the spectrum of `H + P`;
* `exists_eigenvalue_add_le`: the lowest level of `H + P` is at most `E + hi` for every
  eigenvalue `E` of `H`;
* `gapGT_add`: a gap `GapGT hH.eigenvalues Δ` (a level `m₀` with `E_{m₀} + Δ < E_m` for every
  other level `m`) gives `GapGT (H + P).eigenvalues (Δ - (hi - lo))`.

`le_eigenvalues_add_of_abs` and `gapGT_add_of_abs` are the symmetric case `|⟨x, P x⟩| ≤ b ‖x‖²`,
with the constants `ℓ - b` and `Δ - 2 b`. The statements hold for every real `Δ`, `lo`, `hi`
and `b`; they have content when `Δ - (hi - lo) > 0`.

## Method

No min-max theorem is used. On the span `V` of the eigenvectors of `H` other than the ground
state, of codimension one, `H ≥ E₁` with `E₁ > E₀ + Δ` the lowest excited level, so
`H + P ≥ E₁ + lo` on `V`, and at most one eigenvalue of `H + P` lies strictly below `E₁ + lo`
(`Spectral.eigCount_le_of_forall_le_qform`). The lowest level of `H + P` is at most `E₀ + hi` by
the variational principle. A second level within `Δ - (hi - lo)` of it would therefore be a
second eigenvalue below `E₀ + Δ + lo < E₁ + lo`.
-/

open Matrix Finset

namespace CertifiedGroundStates

open CertifiedGaps CertifiedGaps.Spectral

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- A lower bound on the quadratic form of a Hermitian matrix is a lower bound on its
eigenvalues: evaluate the form on the eigenvector `U e_m`. -/
theorem le_eigenvalues_of_le_qform {A : Matrix n n ℂ} (hA : A.IsHermitian) {a : ℝ}
    (h : ∀ x, a * nsq x ≤ qform A x) (m : n) : a ≤ hA.eigenvalues m := by
  have hx := h (eigU hA *ᵥ Pi.single m 1)
  rw [qform_eigU, nsq_eigU, nsq_eq_sum] at hx
  simpa [Pi.single_apply, apply_ite] using hx

/-- The quadratic form of a Hermitian matrix on its `m`-th unit eigenvector is the `m`-th
eigenvalue. -/
theorem qform_eigU_single {A : Matrix n n ℂ} (hA : A.IsHermitian) (m : n) :
    qform A (eigU hA *ᵥ Pi.single m 1) = hA.eigenvalues m := by
  rw [qform_eigU]
  simp [Pi.single_apply, apply_ite]

/-- The eigenvectors `U e_m` have unit norm. -/
theorem nsq_eigU_single {A : Matrix n n ℂ} (hA : A.IsHermitian) (m : n) :
    nsq (eigU hA *ᵥ Pi.single m 1) = 1 := by
  rw [nsq_eigU, nsq_eq_sum]
  simp [Pi.single_apply, apply_ite]

/-- **Variational principle**: a Hermitian matrix on a nonempty index type has a lowest level,
and it is at most `e` whenever some vector `x ≠ 0` has `⟨x, A x⟩ ≤ e ‖x‖²`. -/
theorem exists_min_eigenvalue_le {A : Matrix n n ℂ} (hA : A.IsHermitian) [Nonempty n] :
    ∃ m₀, (∀ m, hA.eigenvalues m₀ ≤ hA.eigenvalues m) ∧
      ∀ (x : n → ℂ) (e : ℝ), 0 < nsq x → qform A x ≤ e * nsq x → hA.eigenvalues m₀ ≤ e := by
  obtain ⟨m₀, -, hm₀⟩ := exists_min_image univ hA.eigenvalues univ_nonempty
  refine ⟨m₀, fun m ↦ hm₀ m (mem_univ m), fun x e hx hxe ↦ ?_⟩
  have h := le_qform_of_le_eigenvalues hA (fun m ↦ hm₀ m (mem_univ m)) x
  exact le_of_mul_le_mul_right (h.trans hxe) hx

section Perturbation

variable {H P : Matrix n n ℂ} (hH : H.IsHermitian) (hHP : (H + P).IsHermitian) {lo hi b ℓ Δ : ℝ}

include hH in
/-- **Eigenvalue lower bound under a perturbation.** If `P ≥ lo` and every eigenvalue of `H` is
at least `ℓ`, every eigenvalue of `H + P` is at least `ℓ + lo`. -/
theorem le_eigenvalues_add (hlo : ∀ x, lo * nsq x ≤ qform P x) (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m)
    (m : n) : ℓ + lo ≤ hHP.eigenvalues m := by
  refine le_eigenvalues_of_le_qform hHP (fun x ↦ ?_) m
  rw [qform_add_left]
  linarith [le_qform_of_le_eigenvalues hH hℓ x, hlo x]

/-- **Variational upper bound under a perturbation.** If `P ≤ hi`, the lowest level of `H + P`
is at most `E + hi` for every eigenvalue `E` of `H`. -/
theorem exists_eigenvalue_add_le (hhi : ∀ x, qform P x ≤ hi * nsq x) (m : n) :
    ∃ m', (∀ k, hHP.eigenvalues m' ≤ hHP.eigenvalues k) ∧
      hHP.eigenvalues m' ≤ hH.eigenvalues m + hi := by
  have : Nonempty n := ⟨m⟩
  obtain ⟨m', hmin, hvar⟩ := exists_min_eigenvalue_le hHP
  refine ⟨m', hmin, hvar (eigU hH *ᵥ Pi.single m 1) _ (by rw [nsq_eigU_single]; norm_num) ?_⟩
  have := hhi (eigU hH *ᵥ Pi.single m 1)
  rw [qform_add_left, qform_eigU_single, nsq_eigU_single] at *
  linarith

/-- **Gap stability.** If `lo ≤ P ≤ hi` as quadratic forms and `H` has a nondegenerate lowest
level with gap larger than `Δ`, then `H + P` has a nondegenerate lowest level with gap larger
than `Δ - (hi - lo)`. -/
theorem gapGT_add (hlo : ∀ x, lo * nsq x ≤ qform P x) (hhi : ∀ x, qform P x ≤ hi * nsq x)
    (hgap : GapGT hH.eigenvalues Δ) : GapGT hHP.eigenvalues (Δ - (hi - lo)) := by
  obtain ⟨m₀, hm₀⟩ := hgap
  obtain ⟨m₀', hmin, hup⟩ := exists_eigenvalue_add_le hH hHP hhi m₀
  refine ⟨m₀', fun m hm ↦ ?_⟩
  -- The excited levels of `H`; nonempty since `m ≠ m₀'` gives two indices.
  have hne : (univ.erase m₀).Nonempty := by
    by_cases h : m = m₀
    · exact ⟨m₀', mem_erase.2 ⟨fun h' ↦ hm (h.trans h'.symm), mem_univ _⟩⟩
    · exact ⟨m, mem_erase.2 ⟨h, mem_univ _⟩⟩
  obtain ⟨m₁, hm₁, hE₁⟩ := exists_min_image (univ.erase m₀) hH.eigenvalues hne
  set E₁ := hH.eigenvalues m₁ with hE₁def
  have hgap₁ : hH.eigenvalues m₀ + Δ < E₁ := hm₀ m₁ (mem_erase.1 hm₁).1
  -- At most one eigenvalue of `H + P` lies strictly below `E₁ + lo`.
  have hcount : eigCount hHP (E₁ + lo) ≤ 1 := by
    refine eigCount_le_of_forall_le_qform hHP (eigSpan hH (univ.erase m₀)) ?_ fun x hx ↦ ?_
    · rw [finrank_eigSpan, card_erase_of_mem (mem_univ _), card_univ]
      have := Fintype.card_pos_iff.2 (⟨m₀⟩ : Nonempty n)
      omega
    · rw [qform_add_left]
      linarith [le_qform_of_mem_eigSpan hH (fun i hi ↦ hE₁ i hi) hx, hlo x]
  by_contra hlt
  rw [not_lt] at hlt
  -- Otherwise both `m₀'` and `m` are counted.
  have hm_lt : hHP.eigenvalues m < E₁ + lo := by linarith
  have hm₀'_lt : hHP.eigenvalues m₀' < E₁ + lo := (hmin m).trans_lt hm_lt
  have hsub : ({m₀', m} : Finset n) ⊆ univ.filter fun i ↦ hHP.eigenvalues i < E₁ + lo := by
    intro i hi
    rcases mem_insert.1 hi with rfl | hi
    · exact mem_filter.2 ⟨mem_univ _, hm₀'_lt⟩
    · rw [mem_singleton.1 hi]
      exact mem_filter.2 ⟨mem_univ _, hm_lt⟩
  have hcard := card_le_card hsub
  rw [card_pair (Ne.symm hm)] at hcard
  exact absurd (hcard.trans hcount) (by norm_num)

include hH in
/-- **Eigenvalue lower bound**, symmetric form: if `|⟨x, P x⟩| ≤ b ‖x‖²` and every eigenvalue
of `H` is at least `ℓ`, every eigenvalue of `H + P` is at least `ℓ - b`. -/
theorem le_eigenvalues_add_of_abs (hP : ∀ x, |qform P x| ≤ b * nsq x)
    (hℓ : ∀ m, ℓ ≤ hH.eigenvalues m) (m : n) : ℓ - b ≤ hHP.eigenvalues m := by
  have := le_eigenvalues_add hH hHP (lo := -b)
    (fun x ↦ by linarith [(abs_le.1 (hP x)).1]) hℓ m
  linarith

/-- **Gap stability**, symmetric form: if `|⟨x, P x⟩| ≤ b ‖x‖²` and `H` has a gap larger than
`Δ`, then `H + P` has a gap larger than `Δ - 2 b`. -/
theorem gapGT_add_of_abs (hP : ∀ x, |qform P x| ≤ b * nsq x) (hgap : GapGT hH.eigenvalues Δ) :
    GapGT hHP.eigenvalues (Δ - 2 * b) := by
  have := gapGT_add hH hHP (lo := -b) (hi := b)
    (fun x ↦ by linarith [(abs_le.1 (hP x)).1]) (fun x ↦ (abs_le.1 (hP x)).2) hgap
  convert this using 1
  ring

end Perturbation

end CertifiedGroundStates
