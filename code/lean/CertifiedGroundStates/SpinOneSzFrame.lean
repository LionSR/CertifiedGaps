/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGaps.Heisenberg.SzBridge
import CertifiedGroundStates.SpinOneObservable

/-!
# Certificates in the `S^z` basis

The Lean Hamiltonian `hamiltonian L` is written in the Cartesian basis; matrix-product states,
the integer matrix `hamiltonianZ L` and diagonal observables (spin correlations, the string
order parameter) live in the `S^z` basis. The two are related by the unitary `szFrame L`.

* `trialBounds_of_sz`: energy and variance bounds of `φ` for `hamiltonianZ L` are `TrialBounds`
  of `szFrame L *ᵥ φ`.
* `groundZ L m₀`: the eigenvector of level `m₀` in the `S^z` basis; `nsq_groundZ`,
  `hamiltonianZ_mulVec_groundZ`.
* `Certified.diagonal_expectation`: for a certificate of `szFrame L *ᵥ φ` with weight bound
  `w ≤ s²`, every real diagonal observable `d` with `|d| ≤ 1` and
  `lo ≤ ⟨φ, d φ⟩ / ‖φ‖² ≤ hi` has ground-state expectation in
  `[lo - (2 s + 2 w), hi + (2 s + 2 w)]`.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg

variable {L : ℕ}

/-- `szFrame L` is unitary: the other order. -/
theorem szFrame_mul_conjTranspose (L : ℕ) : szFrame L * (szFrame L)ᴴ = 1 :=
  mul_eq_one_comm.mp (szFrame_conjTranspose_mul_self L)

theorem hamiltonian_mul_szFrame (hL : L ≠ 1) :
    hamiltonian L * szFrame L = szFrame L * hamiltonianZ L := by
  rw [← conj_hamiltonian hL, ← Matrix.mul_assoc, ← Matrix.mul_assoc, szFrame_mul_conjTranspose,
    Matrix.one_mul]

/-- Bounds on the energy and the variance of `φ` for the integer matrix `hamiltonianZ L` are
trial bounds for `szFrame L *ᵥ φ`. -/
theorem trialBounds_of_sz (hL : L ≠ 1) {φ : (Fin L → Fin 3) → ℂ} {e_lo e_hi V : ℝ}
    (pos : 0 < nsq φ) (lo : e_lo * nsq φ ≤ qform (hamiltonianZ L) φ)
    (hi : qform (hamiltonianZ L) φ ≤ e_hi * nsq φ)
    (var : nsq (hamiltonianZ L *ᵥ φ) * nsq φ - qform (hamiltonianZ L) φ ^ 2 ≤ V * nsq φ ^ 2) :
    TrialBounds L (szFrame L *ᵥ φ) e_lo e_hi V := by
  have hn := nsq_mulVec_of_unitary (szFrame_conjTranspose_mul_self L) φ
  have hq : qform (hamiltonian L) (szFrame L *ᵥ φ) = qform (hamiltonianZ L) φ := by
    rw [qform_mulVec, conj_hamiltonian hL]
  have hH : nsq (hamiltonian L *ᵥ (szFrame L *ᵥ φ)) = nsq (hamiltonianZ L *ᵥ φ) := by
    rw [mulVec_mulVec, hamiltonian_mul_szFrame hL, ← mulVec_mulVec,
      nsq_mulVec_of_unitary (szFrame_conjTranspose_mul_self L)]
  exact ⟨by rwa [hn], by rwa [hn, hq], by rwa [hn, hq], by rwa [hn, hq, hH]⟩

/-- The eigenvector of level `m₀` in the `S^z` basis. -/
noncomputable def groundZ (L : ℕ) (m₀ : Fin L → Fin 3) : (Fin L → Fin 3) → ℂ :=
  (szFrame L)ᴴ *ᵥ levelVector L m₀

/-- `groundZ L m₀` is a unit vector. -/
theorem nsq_groundZ (m₀ : Fin L → Fin 3) : nsq (groundZ L m₀) = 1 := by
  have h : ((szFrame L)ᴴ)ᴴ * (szFrame L)ᴴ = 1 := by
    rw [conjTranspose_conjTranspose]; exact szFrame_mul_conjTranspose L
  rw [groundZ, nsq_mulVec_of_unitary h]
  exact nsq_eigU_single (hamiltonian_isHermitian L) m₀

/-- `groundZ L m₀` is an eigenvector of `hamiltonianZ L` with eigenvalue `spectrum L m₀`. -/
theorem hamiltonianZ_mulVec_groundZ (hL : L ≠ 1) (m₀ : Fin L → Fin 3) :
    hamiltonianZ L *ᵥ groundZ L m₀ = (spectrum L m₀ : ℂ) • groundZ L m₀ := by
  have h1 : hamiltonianZ L * (szFrame L)ᴴ = (szFrame L)ᴴ * hamiltonian L := by
    rw [← conj_hamiltonian hL, Matrix.mul_assoc, szFrame_mul_conjTranspose, Matrix.mul_one]
  rw [groundZ, mulVec_mulVec, h1, ← mulVec_mulVec, levelVector,
    mulVec_eigU_single (hamiltonian_isHermitian L) m₀, mulVec_smul]
  rfl

/-- **Diagonal observables in the true ground state.** Let `φ` be a vector in the `S^z` basis
whose image `szFrame L *ᵥ φ` carries a certificate with weight bound `w ≤ s²`. Then there is a
lowest level `m₀` such that every real diagonal observable `d` with `|d| ≤ 1` and
`lo ≤ ⟨φ, d φ⟩ / ‖φ‖² ≤ hi` has expectation in `[lo - (2 s + 2 w), hi + (2 s + 2 w)]` in the
unit eigenvector `groundZ L m₀` of `hamiltonianZ L`. -/
theorem Certified.diagonal_expectation {φ : (Fin L → Fin 3) → ℂ} {lower upper w s : ℝ}
    (h : Certified L (szFrame L *ᵥ φ) lower upper w) (hφ : 0 < nsq φ) (hs0 : 0 ≤ s)
    (hs : w ≤ s ^ 2) :
    ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧
      ∀ (d : (Fin L → Fin 3) → ℝ) (lo hi : ℝ), (∀ c, |d c| ≤ 1) →
        lo * nsq φ ≤ qform (diagonal fun c ↦ (d c : ℂ)) φ →
        qform (diagonal fun c ↦ (d c : ℂ)) φ ≤ hi * nsq φ →
        lo - (2 * s + 2 * w) ≤ qform (diagonal fun c ↦ (d c : ℂ)) (groundZ L m₀) ∧
          qform (diagonal fun c ↦ (d c : ℂ)) (groundZ L m₀) ≤ hi + (2 * s + 2 * w) := by
  have hn := nsq_mulVec_of_unitary (szFrame_conjTranspose_mul_self L) φ
  obtain ⟨m₀, hmin, hO⟩ := h.ground_expectation (by rwa [hn]) hs0 hs
  refine ⟨m₀, hmin, fun d lo hi hd hlo hhi ↦ ?_⟩
  set D : Matrix (Fin L → Fin 3) (Fin L → Fin 3) ℂ := diagonal fun c ↦ (d c : ℂ) with hD
  have hWW : ((szFrame L)ᴴ)ᴴ * (szFrame L)ᴴ = 1 := by
    rw [conjTranspose_conjTranspose]; exact szFrame_mul_conjTranspose L
  have hconj : (szFrame L)ᴴ * (szFrame L * D * (szFrame L)ᴴ) * szFrame L = D := by
    simp only [← Matrix.mul_assoc, szFrame_conjTranspose_mul_self, Matrix.one_mul]
    rw [Matrix.mul_assoc, szFrame_conjTranspose_mul_self, Matrix.mul_one]
  have hnorm : ∀ x, nsq ((szFrame L * D * (szFrame L)ᴴ) *ᵥ x) ≤ nsq x := by
    intro x
    rw [← mulVec_mulVec, ← mulVec_mulVec,
      nsq_mulVec_of_unitary (szFrame_conjTranspose_mul_self L),
      ← nsq_mulVec_of_unitary hWW x, nsq_eq_sum, nsq_eq_sum]
    refine Finset.sum_le_sum fun c _ ↦ ?_
    rw [hD, mulVec_diagonal, norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs]
    have : d c ^ 2 ≤ 1 := by
      have := hd c
      rw [abs_le] at this
      nlinarith
    nlinarith [sq_nonneg ‖((szFrame L)ᴴ *ᵥ x) c‖]
  have hq : qform (szFrame L * D * (szFrame L)ᴴ) (szFrame L *ᵥ φ) = qform D φ := by
    rw [qform_mulVec, hconj]
  have hg : qform (szFrame L * D * (szFrame L)ᴴ) (levelVector L m₀) = qform D (groundZ L m₀) := by
    rw [groundZ, qform_mulVec, conjTranspose_conjTranspose]
  have := hO (szFrame L * D * (szFrame L)ᴴ) lo hi hnorm (by rwa [hn, hq]) (by rwa [hn, hq])
  rwa [hg] at this

end CertifiedGroundStates.SpinOneHeisenberg
