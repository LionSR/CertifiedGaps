/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import Leaderboard.PressureCheck
import Leaderboard.Record

/-!
# From a pressure-comparison certificate to the two seed purities

For spectra `E L` with partition functions `Z_L(β)`, the hypotheses `Inputs E D ms3 s` state what
the finite comparison uses about the model beyond the moment inequalities of the spatial
direction (`HasSpatialMomentBounds`, of which only `Z_q ≤ Z_p^{q/p}` is used), for the grid of
the certificate `D` (lengths `n i`, inverse temperatures `τ j`, last length `N`) and an energy
shift `s` per site:

* `energy`: the ground energy of the ring of `N` sites is at most `-s N`;
* `base`: the input bounds `e^{-s n τ₀} Z_n(τ₀) ≤ 1 + A i 0` at the first inverse temperature;
* `levels`: at each length the lowest level, three further levels that lie below every other
  level (the first excited level occurs at least three times), and six more levels for each
  trial energy `u` of the certificate, with energy at most `u - s n`;
* `space`: the capped inequality in the spatial direction, with multiplicity 3 or 1.

With a certificate accepted by the checker, `le_of_inputs` bounds the shifted traces
`e^{-a n τ} Z_n(τ) ≤ 1 + A i j`, `a = -E₀(N) / N`, on the whole grid, and `seedBounds_of_inputs`
turns two entries into the seed inequalities `P_s(n, β) ≥ 1 - s₀`, `P_τ(2n, β) ≥ 1 - t₀` of
`Leaderboard.SeedBounds`. The numerators of both purities are at least one after the shift,
by the moment inequalities at every temperature.
-/

namespace Leaderboard.Pressure

open Real Finset CertifiedGaps

/-! ### Moves for a finite list of levels -/

section Levels

variable {κ : Type*} [Fintype κ]

theorem weight_rpow (c t r e : ℝ) :
    (exp (-(c * t)) * exp (-(t * e))) ^ r = exp (-(c * (t * r))) * exp (-(t * r * e)) := by
  rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_mul]
  congr 1
  ring

theorem weight_anti (c : ℝ) {t : ℝ} (ht : 0 ≤ t) {e e' : ℝ} (h : e ≤ e') :
    exp (-(c * t)) * exp (-(t * e')) ≤ exp (-(c * t)) * exp (-(t * e)) :=
  mul_le_mul_of_nonneg_left
    (Real.exp_le_exp.mpr (by nlinarith [mul_nonneg ht (sub_nonneg.mpr h)])) (exp_pos _).le

/-- **A move in time.** The lowest level `m₀` and three levels `T` below all others. -/
theorem time_move (e : κ → ℝ) {m₀ : κ} {T : Finset κ} (h0 : ∀ m, e m₀ ≤ e m) (hT : m₀ ∉ T)
    (hc : T.card = 3) (hTmin : ∀ m ∈ T, ∀ m', m' ≠ m₀ → e m ≤ e m') {c t r C : ℝ} (ht : 0 ≤ t)
    (hr : 1 ≤ r) (hC : exp (-(c * t)) * exp (-(t * e m₀)) ≤ C) :
    exp (-(c * (t * r))) * ∑ m, exp (-(t * r * e m)) ≤
      C ^ r + 3 * (max (exp (-(c * t)) * ∑ m, exp (-(t * e m)) - C) 0 / 3) ^ r := by
  classical
  set w : κ → ℝ := fun m ↦ exp (-(c * t)) * exp (-(t * e m)) with hw
  have hw0 : ∀ m, 0 ≤ w m := fun m ↦ (mul_pos (exp_pos _) (exp_pos _)).le
  have hmono : ∀ m m', e m ≤ e m' → w m' ≤ w m := fun m m' h ↦ weight_anti c ht h
  have hTne : T.Nonempty := by
    rw [← Finset.card_pos, hc]
    norm_num
  obtain ⟨t₁, ht₁⟩ := hTne
  have hTsub : T ⊆ univ.erase m₀ := fun m hm ↦
    mem_erase.mpr ⟨fun h ↦ hT (h ▸ hm), mem_univ _⟩
  have hTeq : ∀ m ∈ T, w m = w t₁ := fun m hm ↦ le_antisymm
    (hmono _ _ (hTmin t₁ ht₁ m (fun h ↦ hT (h ▸ hm))))
    (hmono _ _ (hTmin m hm t₁ (fun h ↦ hT (h ▸ ht₁))))
  have h3 : 3 * w t₁ ≤ ∑ m ∈ univ.erase m₀, w m := by
    have e3 : ∑ m ∈ T, w m = 3 * w t₁ := by
      rw [Finset.sum_congr rfl hTeq, Finset.sum_const, hc]
      simp
    rw [← e3]
    exact Finset.sum_le_sum_of_subset_of_nonneg hTsub fun m _ _ ↦ hw0 m
  have key := sum_rpow_le_capped univ w (m := 3) (r := r) (S := ∑ m, w m) (C := C)
    (u := w t₁) (by norm_num) hr (fun m _ ↦ hw0 m) (mem_univ m₀)
    (fun m _ ↦ hmono _ _ (h0 m)) hC (hw0 t₁)
    (fun m hm ↦ hmono _ _ (hTmin t₁ ht₁ m (ne_of_mem_erase hm))) h3 le_rfl
  have e1 : ∑ m, w m ^ r = exp (-(c * (t * r))) * ∑ m, exp (-(t * r * e m)) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun m _ ↦ weight_rpow c t r (e m)
  have e2 : ∑ m, w m = exp (-(c * t)) * ∑ m, exp (-(t * e m)) := by
    rw [Finset.mul_sum]
  rw [e1, e2] at key
  exact key

omit [Fintype κ] in
/-- A sum over the values of an injective map. -/
theorem sum_extend {α : Type*} [Fintype α] {f : α → κ}
    (hf : Function.Injective f) (g : α → ℝ) (φ : ℝ → ℝ) (hφ : φ 0 = 0) {Q : Finset κ}
    (hQ : ∀ x, f x ∈ Q) :
    ∑ m ∈ Q, φ (Function.extend f g 0 m) = ∑ x, φ (g x) := by
  classical
  have h1 : ∑ m ∈ univ.image f, φ (Function.extend f g 0 m) =
      ∑ m ∈ Q, φ (Function.extend f g 0 m) := by
    apply Finset.sum_subset
    · intro m hm
      obtain ⟨x, -, rfl⟩ := mem_image.mp hm
      exact hQ x
    · intro m _ hm
      rw [Function.extend_apply' _ _ _ (fun ⟨x, hx⟩ ↦ hm (mem_image.mpr ⟨x, mem_univ _, hx⟩))]
      simpa using hφ
  rw [← h1, Finset.sum_image (fun x _ y _ h ↦ hf h)]
  exact Finset.sum_congr rfl fun x _ ↦ by rw [hf.extend_apply]

/-- **A move in time with lower bounds on other weights.** Besides the lowest level and the
three levels `T`, the levels `f x` have energy at most `ub x - σ`. -/
theorem trial_move {α : Type*} [Fintype α] (e : κ → ℝ) {m₀ : κ} {T : Finset κ}
    (hT : m₀ ∉ T) (hc : T.card = 3)
    (hTmin : ∀ m ∈ T, ∀ m', m' ≠ m₀ → e m ≤ e m') {f : α → κ} (hf : Function.Injective f)
    (ub : α → ℝ) {c σ t r C S : ℝ} (hfb : ∀ x, f x ≠ m₀ ∧ f x ∉ T ∧ e (f x) + σ ≤ ub x)
    (ht : 0 ≤ t) (hr : 1 ≤ r) (hg : e m₀ + σ ≤ 0) (hS4 : S ≤ 4)
    (hS : exp (-(σ * t)) * ∑ m, exp (-(t * e m)) ≤ S)
    (hC : exp (-(c * t)) * exp (-(t * e m₀)) ≤ C) :
    exp (-(c * (t * r))) * ∑ m, exp (-(t * r * e m)) ≤
      C ^ r + 3 * (max (exp (-((c - σ) * t)) * (S - ∑ x, exp (-(t * ub x))) - C) 0 / 3) ^ r +
        exp (-((c - σ) * t)) ^ r * ∑ x, exp (-(t * r * ub x)) := by
  classical
  set w : κ → ℝ := fun m ↦ exp (-(c * t)) * exp (-(t * e m)) with hw
  set δ := exp (-((c - σ) * t)) with hδ
  set b : κ → ℝ := Function.extend f (fun x ↦ exp (-(t * ub x))) 0 with hb
  have hw0 : ∀ m, 0 ≤ w m := fun m ↦ (mul_pos (exp_pos _) (exp_pos _)).le
  have hmono : ∀ m m', e m ≤ e m' → w m' ≤ w m := fun m m' h ↦ weight_anti c ht h
  have hTne : T.Nonempty := by
    rw [← Finset.card_pos, hc]
    norm_num
  obtain ⟨t₁, ht₁⟩ := hTne
  have hTsub : T ⊆ univ.erase m₀ := fun m hm ↦
    mem_erase.mpr ⟨fun h ↦ hT (h ▸ hm), mem_univ _⟩
  have hTeq : ∀ m ∈ T, w m = w t₁ := fun m hm ↦ le_antisymm
    (hmono _ _ (hTmin t₁ ht₁ m (fun h ↦ hT (h ▸ hm))))
    (hmono _ _ (hTmin m hm t₁ (fun h ↦ hT (h ▸ ht₁))))
  have hsplit : ∀ y : ℝ, exp (-(c * t)) * exp (-(t * y)) =
      δ * exp (-(t * (y + σ))) := fun y ↦ by
    rw [hδ, ← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  have hδg : δ ≤ w m₀ := by
    change δ ≤ exp (-(c * t)) * exp (-(t * e m₀))
    rw [hsplit]
    have h1 : (1 : ℝ) ≤ exp (-(t * (e m₀ + σ))) := by
      rw [Real.one_le_exp_iff]
      nlinarith [mul_nonneg ht (neg_nonneg.mpr hg)]
    nlinarith [exp_pos (-((c - σ) * t))]
  have hQ : ∀ x, f x ∈ univ.erase m₀ \ T := fun x ↦
    mem_sdiff.mpr ⟨mem_erase.mpr ⟨(hfb x).1, mem_univ _⟩, (hfb x).2.1⟩
  have hbb : ∀ m ∈ univ.erase m₀ \ T, 0 ≤ b m ∧ δ * b m ≤ w m := by
    intro m _
    by_cases h : ∃ x, f x = m
    · obtain ⟨x, rfl⟩ := h
      rw [hb, hf.extend_apply]
      refine ⟨(exp_pos _).le, ?_⟩
      change δ * exp (-(t * ub x)) ≤ exp (-(c * t)) * exp (-(t * e (f x)))
      rw [hsplit]
      refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr ?_) (exp_pos _).le
      nlinarith [mul_nonneg ht (sub_nonneg.mpr (hfb x).2.2)]
    · rw [hb, Function.extend_apply' _ _ _ h]
      simpa using hw0 m
  have hS' : ∑ m, w m ≤ δ * S := by
    have e2 : ∑ m, w m = δ * (exp (-(σ * t)) * ∑ m, exp (-(t * e m))) := by
      rw [← mul_assoc, Finset.mul_sum]
      refine Finset.sum_congr rfl fun m _ ↦ ?_
      change exp (-(c * t)) * exp (-(t * e m)) =
        exp (-((c - σ) * t)) * exp (-(σ * t)) * exp (-(t * e m))
      rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
      congr 1
      ring
    rw [e2]
    exact mul_le_mul_of_nonneg_left hS (exp_pos _).le
  have key := sum_rpow_le_trials univ w b hr (fun m _ ↦ hw0 m) (mem_univ m₀) hTsub hc hTeq
    (fun m hm ↦ hmono _ _ (hTmin t₁ ht₁ m (ne_of_mem_erase hm))) (exp_pos _) hδg hC hbb hS4 hS'
  have e1 : ∑ m, w m ^ r = exp (-(c * (t * r))) * ∑ m, exp (-(t * r * e m)) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun m _ ↦ weight_rpow c t r (e m)
  have e3 : ∑ m ∈ univ.erase m₀ \ T, b m = ∑ x, exp (-(t * ub x)) :=
    sum_extend hf _ (fun y ↦ y) rfl hQ
  have e4 : ∑ m ∈ univ.erase m₀ \ T, b m ^ r = ∑ x, exp (-(t * r * ub x)) := by
    rw [sum_extend hf _ (fun y ↦ y ^ r) (Real.zero_rpow (by linarith)) hQ]
    refine Finset.sum_congr rfl fun x _ ↦ ?_
    rw [← Real.exp_mul]
    congr 1
    ring
  rw [e1, e3, e4] at key
  exact key

end Levels

/-! ### Ground energies and partition functions -/

section Spectra

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- The lowest level of the spectrum at length `L`. -/
noncomputable def ground (E : (L : ℕ) → ι L → ℝ) (L : ℕ) : ℝ :=
  univ.inf' univ_nonempty (E L)

theorem ground_le (E : (L : ℕ) → ι L → ℝ) (L : ℕ) (m : ι L) : ground E L ≤ E L m :=
  Finset.inf'_le _ (mem_univ m)

theorem exists_ground (E : (L : ℕ) → ι L → ℝ) (L : ℕ) : ∃ m, E L m = ground E L := by
  obtain ⟨m, -, h⟩ := Finset.exists_mem_eq_inf' univ_nonempty (E L)
  exact ⟨m, h.symm⟩

theorem ground_eq (E : (L : ℕ) → ι L → ℝ) {L : ℕ} {m₀ : ι L} (h : ∀ m, E L m₀ ≤ E L m) :
    E L m₀ = ground E L := by
  obtain ⟨m, hm⟩ := exists_ground E L
  exact le_antisymm (hm ▸ h m) (ground_le E L m₀)

theorem exp_ground_le (E : (L : ℕ) → ι L → ℝ) (L : ℕ) (β : ℝ) :
    exp (-(β * ground E L)) ≤ partitionFunction E L β := by
  obtain ⟨m, hm⟩ := exists_ground E L
  rw [← hm]
  exact Finset.single_le_sum (f := fun m ↦ exp (-(β * E L m))) (fun _ _ ↦ (exp_pos _).le)
    (mem_univ m)

theorem partitionFunction_le_card (E : (L : ℕ) → ι L → ℝ) (L : ℕ) {β : ℝ} (hβ : 0 ≤ β) :
    partitionFunction E L β ≤ Fintype.card (ι L) * exp (-(β * ground E L)) := by
  have h : ∀ m ∈ (univ : Finset (ι L)), exp (-(β * E L m)) ≤ exp (-(β * ground E L)) :=
    fun m _ ↦ Real.exp_le_exp.mpr (by nlinarith [mul_nonneg hβ (sub_nonneg.mpr (ground_le E L m))])
  have := Finset.sum_le_card_nsmul _ _ _ h
  rw [nsmul_eq_mul] at this
  exact this

/-- Pressure monotonicity at every temperature orders the ground energies per site. -/
theorem ground_le_of_press (E : (L : ℕ) → ι L → ℝ) {n N : ℕ} (hN : 0 < N)
    (h : ∀ β : ℝ, 0 < β →
      partitionFunction E N β ^ ((n : ℝ) / N) ≤ partitionFunction E n β) :
    ground E n ≤ (n : ℝ) / N * ground E N := by
  by_contra hcon
  rw [not_le] at hcon
  set c := ground E n - (n : ℝ) / N * ground E N with hc
  have hc0 : 0 < c := by linarith
  set K : ℝ := ((Fintype.card (ι n) : ℕ) : ℝ) with hK
  have hK1 : (1 : ℝ) ≤ K := by
    have : 1 ≤ Fintype.card (ι n) := Fintype.card_pos
    change (1 : ℝ) ≤ ((Fintype.card (ι n) : ℕ) : ℝ)
    exact_mod_cast this
  set β := K / c with hβ
  have hβ0 : 0 < β := div_pos (by linarith) hc0
  have h1 := h β hβ0
  have h2 : exp (-(β * ground E N)) ^ ((n : ℝ) / N) ≤ partitionFunction E N β ^ ((n : ℝ) / N) :=
    Real.rpow_le_rpow (exp_pos _).le (exp_ground_le E N β) (by positivity)
  have h3 := partitionFunction_le_card E n hβ0.le
  rw [← Real.exp_mul] at h2
  have h4 : exp (-(β * ground E N) * ((n : ℝ) / N)) ≤ K * exp (-(β * ground E n)) :=
    h2.trans (h1.trans h3)
  have h5 : exp (β * c) ≤ K := by
    have e : exp (β * c) = exp (-(β * ground E N) * ((n : ℝ) / N)) * exp (β * ground E n) := by
      rw [← Real.exp_add]
      congr 1
      rw [hc]
      ring
    rw [e]
    calc exp (-(β * ground E N) * ((n : ℝ) / N)) * exp (β * ground E n)
        ≤ K * exp (-(β * ground E n)) * exp (β * ground E n) :=
          mul_le_mul_of_nonneg_right h4 (exp_pos _).le
      _ = K := by
          rw [mul_assoc, ← Real.exp_add]
          simp
  have h6 : β * c = K := by
    rw [hβ]
    field_simp
  rw [h6] at h5
  have := Real.add_one_le_exp K
  linarith

end Spectra

/-! ### The grid of a certificate -/

/-- The last length of the grid. -/
def Data.N (D : Data) : ℕ := D.n (D.ns.length - 1)

theorem grid_facts {D : Data} (hg : gridOk D = true) :
    (∀ i j, i ≤ j → j < D.ns.length → D.n i ≤ D.n j) ∧
      (∀ i j, i ≤ j → j < D.hs.length → D.h i ≤ D.h j) ∧
      (∀ i, i < D.ns.length → Even (D.n i)) ∧
      (∀ i, i < D.ns.length → D.u i ≠ [] → D.Ar i 0 ≤ 3) := by
  simp only [gridOk, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq, List.all_eq_true,
    List.mem_range, List.isEmpty_iff] at hg
  obtain ⟨⟨h1, h2⟩, h3⟩ := hg
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro i j hij
    induction j, hij using Nat.le_induction with
    | base => exact fun _ ↦ le_rfl
    | succ j hj ih =>
      intro hlt
      exact (ih (by omega)).trans (h1 j (by omega)).le
  · intro i j hij
    induction j, hij using Nat.le_induction with
    | base => exact fun _ ↦ le_rfl
    | succ j hj ih =>
      intro hlt
      exact (ih (by omega)).trans (h2 j (by omega)).le
  · intro i hi
    exact Nat.even_iff.mpr (h3 i hi).1
  · intro i hi hne
    have h := (h3 i hi).2.resolve_left hne
    unfold Data.Ar
    rw [div_le_iff₀ (by positivity)]
    exact_mod_cast h

theorem band_eq_sum (t : ℝ) (us : List (ℕ × ℕ)) :
    band t us = ∑ l : Fin us.length, 6 * exp (-(t * ((us[l].1 : ℝ) / us[l].2))) := by
  induction us with
  | nil => simp [band]
  | cons u us ih =>
    unfold band at ih ⊢
    rw [List.map_cons, List.sum_cons, ih]
    simp only [List.length_cons]
    rw [Fin.sum_univ_succ]
    simp

theorem band_eq_sum_prod (t : ℝ) (us : List (ℕ × ℕ)) :
    band t us = ∑ x : Fin us.length × Fin 6, exp (-(t * ((us[x.1].1 : ℝ) / us[x.1].2))) := by
  rw [band_eq_sum, Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun l _ ↦ ?_
  symm
  refine (Finset.sum_eq_card_nsmul (b := exp (-(t * ((us[l].1 : ℝ) / us[l].2))))
    fun y _ ↦ rfl).trans ?_
  rw [Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  norm_num

/-! ### The hypotheses on the model -/

section Inputs

variable {ι : ℕ → Type*} [∀ L, Fintype (ι L)] [∀ L, Nonempty (ι L)]

/-- What the finite comparison uses about the spectra `E`, on the grid of `D`, with the energy
shift `s` per site of the input bounds. -/
structure Inputs (E : (L : ℕ) → ι L → ℝ) (D : Data) (ms3 : Bool) (s : ℝ) : Prop where
  /-- The ground energy of the longest ring is at most `-s N`. -/
  energy : ground E D.N ≤ -(s * D.N)
  /-- The input bounds at the first inverse temperature. -/
  base : ∀ i, i < D.ns.length →
    exp (-(s * D.n i * D.τr 0)) * partitionFunction E (D.n i) (D.τr 0) ≤ 1 + D.Ar i 0
  /-- The lowest level, three levels below all others, and six levels for each trial energy. -/
  levels : ∀ i, i < D.ns.length → ∃ (m₀ : ι (D.n i)) (T : Finset (ι (D.n i)))
    (f : Fin (D.u i).length × Fin 6 → ι (D.n i)),
    (∀ m, E (D.n i) m₀ ≤ E (D.n i) m) ∧ m₀ ∉ T ∧ T.card = 3 ∧
      (∀ m ∈ T, ∀ m', m' ≠ m₀ → E (D.n i) m ≤ E (D.n i) m') ∧ Function.Injective f ∧
      ∀ x, f x ≠ m₀ ∧ f x ∉ T ∧
        E (D.n i) (f x) + s * D.n i ≤ (((D.u i)[x.1]).1 : ℝ) / ((D.u i)[x.1]).2
  /-- The capped inequality in the spatial direction. -/
  space : ∀ j, j < D.hs.length → ∀ h i, h < i → i < D.ns.length → ∀ C : ℝ,
    partitionFunction E D.N (D.τr j) ^ ((D.n h : ℝ) / D.N) ≤ C →
    partitionFunction E (D.n i) (D.τr j) ≤ C ^ ((D.n i : ℝ) / D.n h) +
      mult ms3 * (max (partitionFunction E (D.n h) (D.τr j) - C) 0 / mult ms3) ^
        ((D.n i : ℝ) / D.n h)

variable (E : (L : ℕ) → ι L → ℝ) (D : Data)

/-- The rate `a = -E₀(N) / N` of the shift. -/
noncomputable def rate : ℝ := -(ground E D.N) / D.N

/-- The shifted trace `F(n i, τ j) = e^{-a n τ} Z_n(τ)`. -/
noncomputable def shifted (i j : ℕ) : ℝ :=
  exp (-(rate E D * D.νr i * D.τr j)) * partitionFunction E (D.n i) (D.τr j)

/-- The largest weight of the shifted trace at unit inverse temperature. -/
noncomputable def gweight (i : ℕ) : ℝ := exp (-(ground E (D.n i) + rate E D * D.νr i))

variable {E D} {ms3 : Bool} {s : ℝ}

theorem gweight_rpow (i : ℕ) (t : ℝ) :
    gweight E D i ^ t = exp (-(rate E D * D.νr i * t)) * exp (-(t * ground E (D.n i))) := by
  rw [gweight, ← Real.exp_mul, ← Real.exp_add]
  congr 1
  ring

/-- Positivity of the grid. -/
theorem N_pos (hf : frameOk D = true) : 0 < D.N :=
  ((frame_pos hf).2.2.2.1 _ (Nat.sub_lt (frame_pos hf).1 Nat.one_pos)).1

theorem n_pos (hf : frameOk D = true) {i : ℕ} (hi : i < D.ns.length) : 0 < D.n i :=
  ((frame_pos hf).2.2.2.1 i hi).1

theorem τ_pos (hf : frameOk D = true) {j : ℕ} (hj : j < D.hs.length) : 0 < D.τr j :=
  τr_pos hf ⟨j, hj⟩

theorem rate_mul_N (hf : frameOk D = true) : rate E D * D.N = -(ground E D.N) := by
  have : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  rw [rate]
  field_simp

/-- Pressure monotonicity towards the last length. -/
theorem press (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) {i : ℕ}
    (hi : i < D.ns.length) {β : ℝ} (hβ : 0 < β) :
    partitionFunction E D.N β ^ ((D.n i : ℝ) / D.N) ≤ partitionFunction E (D.n i) β := by
  obtain ⟨hmono, -, heven, -⟩ := grid_facts hg
  have hM := (frame_pos hf).1
  have hlast : D.ns.length - 1 < D.ns.length := Nat.sub_lt hM Nat.one_pos
  have h := (hZ β hβ).le_rpow (D.n i) D.N (hmono 0 i (Nat.zero_le _) hi)
    (hmono i _ (by omega) hlast) (heven i hi) (heven _ hlast)
  have hn : (0 : ℝ) < D.n i := by exact_mod_cast n_pos hf hi
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have hZ := (partitionFunction_pos (E := E) (D.n i) β).le
  have h2 := Real.rpow_le_rpow (partitionFunction_pos (E := E) D.N β).le h
    (by positivity : (0 : ℝ) ≤ (D.n i : ℝ) / D.N)
  rw [← Real.rpow_mul hZ] at h2
  have e : (D.N : ℝ) / D.n i * ((D.n i : ℝ) / D.N) = 1 := by field_simp
  rwa [e, Real.rpow_one] at h2

theorem shift_le_rate (hf : frameOk D = true) (hI : Inputs E D ms3 s) : s ≤ rate E D := by
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  rw [rate, le_div_iff₀ hN]
  linarith [hI.energy]

/-- The ground energy of each grid length, after the shift, is at most zero. -/
theorem ground_add_le (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0))
    {i : ℕ} (hi : i < D.ns.length) : ground E (D.n i) + rate E D * D.n i ≤ 0 := by
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have h := ground_le_of_press E (N_pos hf) fun β hβ ↦ press hf hg hZ hi hβ
  have e : (D.n i : ℝ) / D.N * ground E D.N = -(rate E D * D.n i) := by
    rw [rate]
    field_simp
  linarith

/-- Every shifted trace is at least one, at every temperature. -/
theorem one_le_shifted (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0))
    {i : ℕ} (hi : i < D.ns.length) {β : ℝ} (hβ : 0 < β) :
    1 ≤ exp (-(rate E D * D.n i * β)) * partitionFunction E (D.n i) β := by
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have h1 := press hf hg hZ hi hβ
  have h2 : exp (-(β * ground E D.N)) ^ ((D.n i : ℝ) / D.N) ≤
      partitionFunction E D.N β ^ ((D.n i : ℝ) / D.N) :=
    Real.rpow_le_rpow (exp_pos _).le (exp_ground_le E D.N β) (by positivity)
  rw [← Real.exp_mul] at h2
  have e : -(β * ground E D.N) * ((D.n i : ℝ) / D.N) = rate E D * D.n i * β := by
    rw [rate]
    field_simp
  rw [e] at h2
  have h3 := h2.trans h1
  calc (1 : ℝ) = exp (-(rate E D * D.n i * β)) * exp (rate E D * D.n i * β) := by
        rw [← Real.exp_add]
        simp
    _ ≤ _ := mul_le_mul_of_nonneg_left h3 (exp_pos _).le

/-- **The structure of the shifted traces.** The hypotheses give the power-sum structure
`Sums` used by the finite comparison. -/
theorem sums_of_inputs (hf : frameOk D = true) (hg : gridOk D = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) (hI : Inputs E D ms3 s) :
    Sums (fun i : Fin D.ns.length ↦ D.νr i) (fun j : Fin D.hs.length ↦ D.τr j)
      ⟨D.ns.length - 1, Nat.sub_lt (frame_pos hf).1 Nat.one_pos⟩ ⟨0, (frame_pos hf).2.1⟩
      3 (mult ms3) (fun i ↦ D.u i ≠ []) (fun i ↦ D.Ar i 0)
      (fun i ↦ band (D.τr 0) (D.u i)) (fun i j ↦ band (D.τr j) (D.u i))
      (fun i j ↦ shifted E D i j) (fun i ↦ gweight E D i) := by
  obtain ⟨hmono, hhmono, heven, hbase3⟩ := grid_facts hg
  have hN : (0 : ℝ) < D.N := by exact_mod_cast N_pos hf
  have hsa := shift_le_rate hf hI
  have hτmono : ∀ k j : Fin D.hs.length, k < j → 1 ≤ D.τr j / D.τr k := fun k j hkj ↦ by
    have h1 := τr_pos hf k
    rw [le_div_iff₀ h1, one_mul]
    have : (D.h k : ℝ) ≤ D.h j := by exact_mod_cast hhmono k j (le_of_lt hkj) j.isLt
    unfold Data.τr
    linarith
  refine ⟨fun i ↦ exp_pos _, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · -- the largest weight is a term of the trace
    intro i j
    rw [gweight_rpow]
    exact mul_le_mul_of_nonneg_left
      (exp_ground_le E (D.n i) (D.τr j)) (exp_pos _).le
  · -- pressure monotonicity
    intro i j
    have h := press hf hg hZ i.isLt (τr_pos hf j)
    change shifted E D (D.ns.length - 1) j ^ (D.νr i / D.νr (D.ns.length - 1)) ≤ shifted E D i j
    unfold shifted
    have eN : D.νr (D.ns.length - 1) = D.N := rfl
    rw [eN, Real.mul_rpow (exp_pos _).le (partitionFunction_pos _ _ _).le, ← Real.exp_mul]
    have e : -(rate E D * (D.N : ℝ) * D.τr j) * (D.νr i / D.N) = -(rate E D * D.νr i * D.τr j) := by
      field_simp
    rw [e]
    exact mul_le_mul_of_nonneg_left h (exp_pos _).le
  · -- the input bounds
    intro i
    have h := hI.base i i.isLt
    have hn : (0 : ℝ) ≤ D.n i := by positivity
    have hτ := (τr_pos hf ⟨0, (frame_pos hf).2.1⟩).le
    have h1 : exp (-(rate E D * D.νr i * D.τr 0)) ≤ exp (-(s * D.n i * D.τr 0)) := by
      apply Real.exp_le_exp.mpr
      unfold Data.νr
      nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr hsa) hn) hτ]
    exact (mul_le_mul_of_nonneg_right h1 (partitionFunction_pos _ _ _).le).trans h
  · -- time
    intro i k j hkj C hC
    obtain ⟨m₀, T, f, h0, hT, hc, hTmin, -, -⟩ := hI.levels i i.isLt
    have hk := τr_pos hf k
    have hC' : exp (-(rate E D * D.νr i * D.τr k)) * exp (-(D.τr k * E (D.n i) m₀)) ≤ C := by
      rw [ground_eq E h0, ← gweight_rpow]
      exact hC
    have key := time_move (E (D.n i)) h0 hT hc hTmin hk.le (hτmono k j hkj) hC'
    have e : D.τr k * (D.τr j / D.τr k) = D.τr j := by field_simp
    rw [e] at key
    exact key
  · -- space
    intro j h i hhi C hC
    change shifted E D (D.ns.length - 1) j ^ (D.νr h / D.νr (D.ns.length - 1)) ≤ C at hC
    have eN : D.νr (D.ns.length - 1) = D.N := rfl
    have hνh := νr_pos hf h
    set σ := exp (-(rate E D * D.νr h * D.τr j)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have hg' : partitionFunction E D.N (D.τr j) ^ ((D.n h : ℝ) / D.N) ≤ C / σ := by
      rw [le_div_iff₀ hσ0, mul_comm]
      unfold shifted at hC
      rw [eN, Real.mul_rpow (exp_pos _).le (partitionFunction_pos _ _ _).le, ← Real.exp_mul] at hC
      have e : -(rate E D * (D.N : ℝ) * D.τr j) * (D.νr h / D.N) =
          -(rate E D * D.νr h * D.τr j) := by
        field_simp
      rwa [e] at hC
    have hC0 : 0 ≤ C / σ :=
      (Real.rpow_nonneg (partitionFunction_pos _ _ _).le _).trans hg'
    have h' := scale_move (r := D.νr i / D.νr h) hσ0 hC0 (mult_pos ms3)
      (hI.space j j.isLt h i hhi i.isLt _ hg')
    have e1 : σ ^ (D.νr i / D.νr h) = exp (-(rate E D * D.νr i * D.τr j)) := by
      rw [hσ, ← Real.exp_mul]
      congr 1
      field_simp
    rw [e1, mul_div_cancel₀ _ hσ0.ne'] at h'
    exact h'
  · -- trial
    intro i hne
    have hτ0 := τr_pos hf ⟨0, (frame_pos hf).2.1⟩
    have hn : (0 : ℝ) ≤ D.n i := by positivity
    refine ⟨exp (-((rate E D * D.νr i - s * D.n i) * D.τr 0)), exp_pos _, ?_, ?_⟩
    · rw [Real.exp_le_one_iff]
      unfold Data.νr
      nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr hsa) hn) hτ0.le]
    intro j hj C hC
    obtain ⟨m₀, T, f, h0, hT, hc, hTmin, hf', hfb⟩ := hI.levels i i.isLt
    have hC' : exp (-(rate E D * D.νr i * D.τr 0)) * exp (-(D.τr 0 * E (D.n i) m₀)) ≤ C := by
      rw [ground_eq E h0, ← gweight_rpow]
      exact hC
    have hg0 : E (D.n i) m₀ + s * D.n i ≤ 0 := by
      have := ground_add_le hf hg hZ i.isLt
      rw [ground_eq E h0]
      nlinarith [mul_nonneg (sub_nonneg.mpr hsa) hn]
    have hS4 : 1 + D.Ar i 0 ≤ 4 := by linarith [hbase3 i i.isLt hne]
    have key := trial_move (E (D.n i)) hT hc hTmin hf'
      (fun x ↦ (((D.u i)[x.1]).1 : ℝ) / ((D.u i)[x.1]).2) hfb hτ0.le
      (hτmono ⟨0, (frame_pos hf).2.1⟩ j hj) hg0 hS4 (hI.base i i.isLt) hC'
    have e : D.τr 0 * (D.τr j / D.τr 0) = D.τr j := by field_simp
    rw [e, ← band_eq_sum_prod, ← band_eq_sum_prod] at key
    exact key

/-- **The bounds on the grid.** With the hypotheses on the model and a certificate accepted by
the checker, `e^{-a n τ} Z_n(τ) ≤ 1 + A i j` at every grid point. -/
theorem le_of_inputs (hc : constsOk = true) (hf : frameOk D = true) (hg : gridOk D = true)
    (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) (hI : Inputs E D ms3 s) {i j : ℕ}
    (hi : i < D.ns.length) (hj : j < D.hs.length) : shifted E D i j ≤ 1 + D.Ar i j := by
  have hS := sums_of_inputs hf hg hZ hI
  have hlast : gweight E D (D.ns.length - 1) = 1 := by
    have e : D.νr (D.ns.length - 1) = D.N := rfl
    rw [gweight, e, rate_mul_N hf]
    simp [Data.N]
  exact le_of_cert (fun i ↦ νr_pos hf i) (fun j ↦ τr_pos hf j) (by norm_num) (mult_pos ms3) hS
    hlast (cert_of_checks hc hf hr) ⟨i, hi⟩ ⟨j, hj⟩

theorem one_sub_le_inv_sq {z : ℝ} (hz : 0 ≤ z) : 1 - 2 * z ≤ 1 / (1 + z) ^ 2 := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_nonneg hz hz, mul_nonneg (mul_nonneg hz hz) hz]

/-- **The seed purities.** If row `i` has length `n`, row `i'` length `2 n` and column `j`
inverse temperature `β`, then `P_s(n, β) ≥ 1 - 2 A i j` and `P_τ(2n, β) ≥ 1 - 2 A i' j`. -/
theorem purities_of_inputs (hc : constsOk = true) (hf : frameOk D = true) (hg : gridOk D = true)
    (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true)
    (hZ : HasSpatialMomentBounds E (D.n 0)) (hI : Inputs E D ms3 s) {i i' j : ℕ}
    (hi : i < D.ns.length) (hi' : i' < D.ns.length) (hj : j < D.hs.length)
    (h2 : D.n i' = 2 * D.n i) :
    1 - 2 * D.Ar i j ≤ spatialPurity E (D.n i) (D.τr j) ∧
      1 - 2 * D.Ar i' j ≤ thermalPurity E (2 * D.n i) (D.τr j) := by
  have hτ := τ_pos hf hj
  have hA := le_of_inputs hc hf hg hr hZ hI hi hj
  have hA' := le_of_inputs hc hf hg hr hZ hI hi' hj
  have h1 := one_le_shifted hf hg hZ hi hτ
  have h1' := one_le_shifted hf hg hZ hi' hτ
  have h1'' := one_le_shifted hf hg hZ hi' (β := 2 * D.τr j) (by positivity)
  unfold shifted Data.νr at hA hA'
  have hz : 0 ≤ D.Ar i j := by linarith
  have hz' : 0 ≤ D.Ar i' j := by linarith
  set a := rate E D with ha
  constructor
  · refine (one_sub_le_inv_sq hz).trans ?_
    unfold spatialPurity
    rw [← h2]
    set σ := exp (-(a * D.n i * D.τr j)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have e : exp (-(a * D.n i' * D.τr j)) = σ ^ 2 := by
      have hn2 : (D.n i' : ℝ) = 2 * D.n i := by rw [h2, Nat.cast_mul, Nat.cast_ofNat]
      rw [hσ, sq, ← Real.exp_add, hn2]
      exact congrArg exp (by ring)
    rw [e] at h1'
    have hZ := partitionFunction_pos (E := E) (D.n i) (D.τr j)
    rw [div_le_div_iff₀ (by positivity) (by positivity), one_mul]
    calc partitionFunction E (D.n i) (D.τr j) ^ 2
        ≤ (σ ^ 2 * partitionFunction E (D.n i') (D.τr j)) *
          partitionFunction E (D.n i) (D.τr j) ^ 2 :=
          le_mul_of_one_le_left (by positivity) h1'
      _ = partitionFunction E (D.n i') (D.τr j) *
          (σ * partitionFunction E (D.n i) (D.τr j)) ^ 2 := by ring
      _ ≤ partitionFunction E (D.n i') (D.τr j) * (1 + D.Ar i j) ^ 2 :=
          mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hA 2)
            (partitionFunction_pos _ _ _).le
  · refine (one_sub_le_inv_sq hz').trans ?_
    unfold thermalPurity
    rw [← h2]
    set σ := exp (-(a * D.n i' * D.τr j)) with hσ
    have hσ0 : 0 < σ := exp_pos _
    have e : exp (-(a * D.n i' * (2 * D.τr j))) = σ ^ 2 := by
      rw [hσ, sq, ← Real.exp_add]
      exact congrArg exp (by ring)
    rw [e] at h1''
    have hZ := partitionFunction_pos (E := E) (D.n i') (D.τr j)
    rw [div_le_div_iff₀ (by positivity) (by positivity), one_mul]
    calc partitionFunction E (D.n i') (D.τr j) ^ 2
        ≤ (σ ^ 2 * partitionFunction E (D.n i') (2 * D.τr j)) *
          partitionFunction E (D.n i') (D.τr j) ^ 2 :=
          le_mul_of_one_le_left (by positivity) h1''
      _ = partitionFunction E (D.n i') (2 * D.τr j) *
          (σ * partitionFunction E (D.n i') (D.τr j)) ^ 2 := by ring
      _ ≤ partitionFunction E (D.n i') (2 * D.τr j) * (1 + D.Ar i' j) ^ 2 :=
          mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hA' 2)
            (partitionFunction_pos _ _ _).le

end Inputs

/-- **The seed inequalities.** With the entries checked by `seedOk` (length `n`, inverse
temperature `h / 2`, bounds `10 ^ -k / 2` and `10 ^ -k`), the hypotheses on the model give the
seeds `P_s(n, β) ≥ 1 - 10 ^ -k` and `P_τ(2n, β) ≥ 1 - 2 · 10 ^ -k`. -/
theorem seedBounds_of_inputs {d : Type*} [Fintype d] [DecidableEq d] [Nonempty d]
    {spectrum : (L : ℕ) → (Fin L → d) → ℝ} {D : Data} {ms3 : Bool} {σ : ℝ} {i i' j n h k : ℕ}
    (hc : constsOk = true) (hf : frameOk D = true) (hg : gridOk D = true)
    (hr : ∀ i, i < D.ns.length → rowOk ms3 D i = true) (hseed : seedOk D i i' j n h k = true)
    (hZ : HasSpatialMomentBounds spectrum (D.n 0)) (hI : Inputs spectrum D ms3 σ) {β s t : ℚ}
    (hβ : β = (h : ℚ) / 2) (hs : s = 1 / 10 ^ k) (ht : t = 2 / 10 ^ k) :
    SeedBounds spectrum n β s t := by
  have hβ : (β : ℝ) = (h : ℝ) / 2 := by
    simp only [hβ, Rat.cast_div, Rat.cast_natCast, Rat.cast_ofNat]
  have hs : (s : ℝ) = 1 / 10 ^ k := by
    simp only [hs, Rat.cast_div, Rat.cast_one, Rat.cast_pow, Rat.cast_ofNat]
  have ht : (t : ℝ) = 2 / 10 ^ k := by
    simp only [ht, Rat.cast_div, Rat.cast_pow, Rat.cast_ofNat]
  simp only [seedOk, Bool.and_eq_true, decide_eq_true_eq] at hseed
  obtain ⟨⟨⟨⟨⟨⟨⟨hi, hi'⟩, hj⟩, hn⟩, hn'⟩, hh⟩, h1⟩, h2⟩ := hseed
  have hp := purities_of_inputs hc hf hg hr hZ hI hi hi' hj (by rw [hn', hn])
  have hτ : D.τr j = β := by rw [hβ, Data.τr, hh]
  rw [hn, hτ] at hp
  have hA : 2 * D.Ar i j ≤ 1 / 10 ^ k := by
    unfold Data.Ar
    rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity), one_mul]
    exact_mod_cast h1
  have hA' : D.Ar i' j ≤ 1 / 10 ^ k := by
    unfold Data.Ar
    rw [div_le_div_iff₀ (by positivity) (by positivity), one_mul]
    exact_mod_cast h2
  have e : (2 : ℝ) / 10 ^ k = 2 * (1 / 10 ^ k) := by ring
  exact ⟨by rw [hs]; linarith [hp.1], by rw [ht, e]; linarith [hp.2]⟩

end Leaderboard.Pressure
