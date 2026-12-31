/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureBridge
import CertifiedGaps.Ring.Gap

/-!
# The capped inequality in the spatial direction, with multiplicity one

For a reflection-positive ring the hypothesis `Inputs.space` with multiplicity one needs no
assumption: `Z_q ≤ C^{q/p} + (Z_p - C)₊^{q/p}` for even `p ≤ q` and every cap
`C ≥ Z_N^{p/N}` (`RPRing.hasSpatialCaps`). The Trotter approximants have the moment form
`Z_L = ∑ᵢ μᵢ^L`, where `μᵢ^p ≤ (∑ᵢ μᵢ^N)^{p/N}` and the capped power-sum inequality apply, and
the inequality passes to the limit with the caps `max C (Z_N^{p/N})` of the approximants.

`inputs_of_caps` builds the hypotheses `Inputs E D false s` of a certificate checked with
multiplicity one in space from the three remaining ones.
-/

namespace Leaderboard.Pressure

open Real Filter CertifiedGaps

/-- The capped inequality for a moment form. -/
theorem capped_of_hasMomentForm {Z : ℕ → ℝ} {n₀ : ℕ} (h : HasMomentForm Z n₀) {p q N : ℕ}
    (hp0 : 0 < p) (hN0 : 0 < N) (hp : n₀ ≤ p) (hpq : p ≤ q) (hN : n₀ ≤ N) (hpe : Even p)
    (hqe : Even q) (hNe : Even N) {C : ℝ} (hC : Z N ^ ((p : ℝ) / N) ≤ C) :
    Z q ≤ C ^ ((q : ℝ) / p) + max (Z p - C) 0 ^ ((q : ℝ) / p) := by
  obtain ⟨μ, hμ, hsum⟩ := h
  have hpR : (0 : ℝ) < p := by exact_mod_cast hp0
  have hNR : (0 : ℝ) < N := by exact_mod_cast hN0
  have hr : (1 : ℝ) ≤ (q : ℝ) / p := by
    rw [le_div_iff₀ hpR, one_mul]
    exact_mod_cast hpq
  have hw : ∀ i, 0 ≤ μ i ^ p := fun i ↦ pow_nonneg (hμ i) p
  have hwC : ∀ i, μ i ^ p ≤ C := fun i ↦ by
    have h1 : μ i ^ N ≤ Z N := le_hasSum (hsum N hN hNe) i fun j _ ↦ pow_nonneg (hμ j) N
    have h2 := Real.rpow_le_rpow (pow_nonneg (hμ i) N) h1
      (by positivity : (0 : ℝ) ≤ (p : ℝ) / N)
    have e : (μ i ^ N) ^ ((p : ℝ) / N) = μ i ^ p := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (hμ i), ← Real.rpow_natCast]
      congr 1
      field_simp
    rw [e] at h2
    exact h2.trans hC
  have hC0 : 0 ≤ C := (hw 0).trans (hwC 0)
  have hq : HasSum (fun i ↦ (μ i ^ p) ^ ((q : ℝ) / p)) (Z q) := by
    have e : (fun i ↦ (μ i ^ p) ^ ((q : ℝ) / p)) = fun i ↦ μ i ^ q := by
      funext i
      rw [← Real.rpow_natCast, ← Real.rpow_mul (hμ i), ← Real.rpow_natCast]
      congr 1
      field_simp
    rw [e]
    exact hsum q (hp.trans hpq) hqe
  exact hasSum_rpow_le_cap hr hC0 hw hwC (hsum p hp hpe) le_rfl hq

/-- The capped inequality passes to limits of moment forms. -/
theorem capped_of_tendsto {α : Type*} {l : Filter α} [l.NeBot] {Zs : α → ℕ → ℝ} {Z : ℕ → ℝ}
    {n₀ : ℕ} (hZs : ∀ᶠ a in l, HasMomentForm (Zs a) n₀)
    (hlim : ∀ L, n₀ ≤ L → Even L → Tendsto (fun a ↦ Zs a L) l (nhds (Z L))) {p q N : ℕ}
    (hp0 : 0 < p) (hN0 : 0 < N) (hp : n₀ ≤ p) (hpq : p ≤ q) (hN : n₀ ≤ N) (hpe : Even p)
    (hqe : Even q) (hNe : Even N) {C : ℝ} (hC : Z N ^ ((p : ℝ) / N) ≤ C) :
    Z q ≤ C ^ ((q : ℝ) / p) + max (Z p - C) 0 ^ ((q : ℝ) / p) := by
  have hr0 : (0 : ℝ) ≤ (q : ℝ) / p := by positivity
  -- the caps of the approximants
  have hcap : Tendsto (fun a ↦ max C (Zs a N ^ ((p : ℝ) / N))) l (nhds C) := by
    have h1 : Tendsto (fun a ↦ Zs a N ^ ((p : ℝ) / N)) l (nhds (Z N ^ ((p : ℝ) / N))) :=
      (hlim N hN hNe).rpow_const (Or.inr (by positivity))
    have h2 := (tendsto_const_nhds (x := C)).max h1
    rwa [max_eq_left hC] at h2
  have hrhs : Tendsto (fun a ↦ max C (Zs a N ^ ((p : ℝ) / N)) ^ ((q : ℝ) / p) +
      max (Zs a p - max C (Zs a N ^ ((p : ℝ) / N))) 0 ^ ((q : ℝ) / p)) l
      (nhds (C ^ ((q : ℝ) / p) + max (Z p - C) 0 ^ ((q : ℝ) / p))) :=
    (hcap.rpow_const (Or.inr hr0)).add
      ((((hlim p hp hpe).sub hcap).max tendsto_const_nhds).rpow_const (Or.inr hr0))
  exact le_of_tendsto_of_tendsto (hlim q (hp.trans hpq) hqe) hrhs
    (hZs.mono fun a ha ↦ capped_of_hasMomentForm ha hp0 hN0 hp hpq hN hpe hqe hNe
      (le_max_right _ _))

section Spectra

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- The capped inequality of the spatial direction with multiplicity one, at every `β > 0`:
`Z_q ≤ C^{q/p} + (Z_p - C)₊^{q/p}` for even `n₀ ≤ p ≤ q`, even `N ≥ n₀` and
`C ≥ Z_N^{p/N}`. -/
def HasSpatialCaps (E : (L : ℕ) → ι L → ℝ) (n₀ : ℕ) : Prop :=
  ∀ β : ℝ, 0 < β → ∀ p q N : ℕ, n₀ ≤ p → p ≤ q → n₀ ≤ N → Even p → Even q → Even N →
    ∀ C : ℝ, partitionFunction E N β ^ ((p : ℝ) / N) ≤ C →
      partitionFunction E q β ≤ C ^ ((q : ℝ) / p) +
        max (partitionFunction E p β - C) 0 ^ ((q : ℝ) / p)

/-- **Hypotheses with multiplicity one in space.** The spatial hypothesis follows from
`HasSpatialCaps`. -/
theorem inputs_of_caps {E : (L : ℕ) → ι L → ℝ} {D : Data} {s : ℝ} (hf : frameOk D = true)
    (hg : gridOk D = true) (hcaps : HasSpatialCaps E (D.n 0))
    (energy : ground E D.N ≤ -(s * D.N))
    (base : ∀ i, i < D.ns.length →
      exp (-(s * D.n i * D.τr 0)) * partitionFunction E (D.n i) (D.τr 0) ≤ 1 + D.Ar i 0)
    (levels : ∀ i, i < D.ns.length → ∃ (m₀ : ι (D.n i)) (T : Finset (ι (D.n i)))
      (f : Fin (D.u i).length × Fin 6 → ι (D.n i)),
      (∀ m, E (D.n i) m₀ ≤ E (D.n i) m) ∧ m₀ ∉ T ∧ T.card = 3 ∧
        (∀ m ∈ T, ∀ m', m' ≠ m₀ → E (D.n i) m ≤ E (D.n i) m') ∧ Function.Injective f ∧
        ∀ x, f x ≠ m₀ ∧ f x ∉ T ∧
          E (D.n i) (f x) + s * D.n i ≤ (((D.u i)[x.1]).1 : ℝ) / ((D.u i)[x.1]).2) :
    Inputs E D false s where
  energy := energy
  base := base
  levels := levels
  space j hj h i hhi hi C hC := by
    obtain ⟨hmono, -, heven, -⟩ := grid_facts hg
    have hM := (frame_pos hf).1
    have hlast : D.ns.length - 1 < D.ns.length := Nat.sub_lt hM Nat.one_pos
    have hh : h < D.ns.length := hhi.trans hi
    have key := hcaps (D.τr j) (τ_pos hf hj) (D.n h) (D.n i) D.N
      (hmono 0 h (Nat.zero_le _) hh) (hmono h i hhi.le hi) (hmono 0 _ (Nat.zero_le _) hlast)
      (heven h hh) (heven i hi) (heven _ hlast) C hC
    simpa [mult] using key

end Spectra

/-- **Reflection-positive rings have the capped inequality** above length `2`. -/
theorem _root_.CertifiedGaps.RPRing.hasSpatialCaps {d ι : Type} [Fintype d] [DecidableEq d]
    [Fintype ι] [Nonempty d] (R : RPRing d ι) :
    HasSpatialCaps (ι := fun L ↦ Fin L → d) R.spectrum 2 := by
  intro β hβ p q N hp hpq hN hpe hqe hNe C hC
  simp only [CertifiedGaps.partitionFunction, ← RPRing.partitionFunction_eq_sum] at hC ⊢
  exact capped_of_tendsto (Zs := fun M ↦ R.trotterTrace M β)
    (Z := fun L ↦ R.partitionFunction L β)
    (Eventually.of_forall fun M ↦ R.hasMomentForm_trotterTrace M hβ)
    (fun L _ _ ↦ R.tendsto_trotterTrace β L) (by omega) (by omega) hp hpq hN hpe hqe hNe hC

end Leaderboard.Pressure
