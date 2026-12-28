/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGaps.Ring.Gap

/-!
# The ground energy per cell of a reflection-positive ring increases with the length

The transfer-operator inequalities `Z_q(β) ≤ Z_p(β)^{q/p}` (even `p ≤ q`, every `β > 0`), which
hold for every reflection-positive ring, give in the limit `β → ∞`

  `E₀(q) / q ≥ E₀(p) / p`  for even `p ≤ q`.

A lower bound on the ground energy of a small ring is therefore a lower bound on the ground
energy of every longer even ring (`mul_le_spectrum`, `RPRing.mul_le_spectrum`). This is the
a priori bound that selects the branch in `CertifiedGroundStates.exists_certificate_of_gapGT`.
-/

open Real Finset

namespace CertifiedGroundStates

open CertifiedGaps

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- If `Z_q(β) ≤ Z_p(β)^{q/p}` for every `β > 0` and `a` is a lower bound on the spectrum at
length `p`, then `(q / p) a` is a lower bound on the spectrum at length `q`. -/
theorem mul_le_spectrum_of_le_rpow {E : (L : ℕ) → ι L → ℝ} {p q : ℕ} (hp : 0 < p) (hq : 0 < q)
    (h : ∀ β : ℝ, 0 < β → partitionFunction E q β ≤ partitionFunction E p β ^ ((q : ℝ) / p))
    {a : ℝ} (ha : ∀ m, a ≤ E p m) (m : ι q) : (q : ℝ) / p * a ≤ E q m := by
  set c : ℝ := (q : ℝ) / p with hc
  have hc0 : 0 < c := div_pos (Nat.cast_pos.mpr hq) (Nat.cast_pos.mpr hp)
  set N : ℝ := (Fintype.card (ι p) : ℝ) with hN
  have hN1 : 1 ≤ N := by
    rw [hN]; exact_mod_cast Fintype.card_pos
  by_contra hlt
  rw [not_le] at hlt
  have hgap : 0 < c * a - E q m := by linarith
  -- At inverse temperature `β` the inequality reads `β (c a - E_q m) ≤ c log N`.
  have key : ∀ β : ℝ, 0 < β → β * (c * a - E q m) ≤ c * log N := by
    intro β hβ
    have hZq : exp (-(β * E q m)) ≤ partitionFunction E q β :=
      single_le_sum (f := fun m ↦ exp (-(β * E q m))) (fun _ _ ↦ (exp_pos _).le) (mem_univ m)
    have hZp : partitionFunction E p β ≤ N * exp (-(β * a)) := by
      have : ∀ m' ∈ (univ : Finset (ι p)), exp (-(β * E p m')) ≤ exp (-(β * a)) := fun m' _ ↦
        exp_le_exp.mpr (by nlinarith [ha m'])
      calc partitionFunction E p β ≤ ∑ _m' : ι p, exp (-(β * a)) := sum_le_sum this
        _ = N * exp (-(β * a)) := by rw [sum_const, card_univ, nsmul_eq_mul]
    have hZp0 : 0 ≤ partitionFunction E p β := sum_nonneg fun _ _ ↦ (exp_pos _).le
    have hpos : 0 < N * exp (-(β * a)) := mul_pos (by linarith) (exp_pos _)
    have hchain : exp (-(β * E q m)) ≤ (N * exp (-(β * a))) ^ c :=
      hZq.trans ((h β hβ).trans (rpow_le_rpow hZp0 hZp hc0.le))
    have hlog := log_le_log (exp_pos _) hchain
    rw [log_exp, log_rpow hpos, log_mul (by linarith) (exp_pos _).ne', log_exp] at hlog
    nlinarith
  have hβ : 0 < (c * log N + 1) / (c * a - E q m) :=
    div_pos (by nlinarith [log_nonneg hN1]) hgap
  have := key _ hβ
  rw [div_mul_cancel₀ _ hgap.ne'] at this
  linarith

/-- **Monotonicity of the ground energy per cell**, for spectra with the spatial moment
inequalities above `n₀`: for even `n₀ ≤ p ≤ q`, a lower bound `a` on the spectrum at length `p`
gives the lower bound `(q / p) a` at length `q`. -/
theorem mul_le_spectrum {E : (L : ℕ) → ι L → ℝ} {n₀ : ℕ} (hE : HasSpatialMomentBounds E n₀)
    {p q : ℕ} (hp0 : 0 < p) (hp : n₀ ≤ p) (hpq : p ≤ q) (hpe : Even p) (hqe : Even q)
    {a : ℝ} (ha : ∀ m, a ≤ E p m) (m : ι q) : (q : ℝ) / p * a ≤ E q m :=
  mul_le_spectrum_of_le_rpow hp0 (hp0.trans_le hpq)
    (fun β hβ ↦ (hE β hβ).le_rpow p q hp hpq hpe hqe) ha m

/-- **Monotonicity of the ground energy per cell of a reflection-positive ring**: for even
`2 ≤ p ≤ q`, if every eigenvalue of `H_p` is at least `a`, every eigenvalue of `H_q` is at least
`(q / p) a`. -/
theorem _root_.CertifiedGaps.RPRing.mul_le_spectrum {d ι' : Type} [Fintype d] [DecidableEq d]
    [Fintype ι'] [Nonempty d] (R : RPRing d ι') {p q : ℕ} (hp : 2 ≤ p) (hpq : p ≤ q)
    (hpe : Even p) (hqe : Even q) {a : ℝ} (ha : ∀ m, a ≤ R.spectrum p m) (m : Fin q → d) :
    (q : ℝ) / p * a ≤ R.spectrum q m :=
  CertifiedGroundStates.mul_le_spectrum (ι := fun L ↦ Fin L → d) R.hasSpatialMomentBounds (by
    omega) hp hpq
    hpe hqe ha m

end CertifiedGroundStates
