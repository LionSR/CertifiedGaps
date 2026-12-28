/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOne
import CertifiedGroundStates.SpinOneGap

/-!
# Ground-state certificates for the spin-1 Heisenberg ring, 56 to 1024 sites

Numerical instances of `SpinOneHeisenberg.certificate`. The hypotheses are three finite
statements certified by computer outside Lean:

* `SeedBounds spectrum 56 (667/32) …`: the purity seed at 56 sites behind the gap `Δ_L > 3/20`
  (`data/models/blbq_lifted_seed`, point `theta_0`);
* `∀ m, -22.446808 ≤ spectrum 16 m`: a Collatz–Wielandt lower bound on the ring of 16 sites
  (`code/rigorous-rg/scripts/cw_certify_spin1.jl`, exact integer arithmetic);
* `TrialBounds L ψ e_lo e_hi V`: decimal bounds on the energy and the energy variance of a
  vector `ψ` on the ring of `L` sites. For the bond-dimension-26 integer matrix-product state
  they follow from exact integers (`scripts/trial_moments_exact.jl`, `certificate_chain.jl`).

The conclusions: a two-sided bound on the ground energy `E₀(L)` and an upper bound on the weight
of `ψ` outside the ground state, for `L = 56, 64, 128, 256, 512, 1024`. The lower bound at each
length is the a priori bound at the next (`RPRing.mul_le_spectrum`), so the certificates form a
chain that starts from the single small ring of 16 sites.
-/

open Matrix

namespace CertifiedGroundStates.SpinOneHeisenberg

open CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg Leaderboard

/-- Decimal bounds on the energy and the energy variance of a vector on the ring of `L` sites:
`ψ ≠ 0`, `e_lo ≤ ⟨H⟩ ≤ e_hi`, `⟨H²⟩ - ⟨H⟩² ≤ V`. -/
structure TrialBounds (L : ℕ) (ψ : (Fin L → Fin 3) → ℂ) (e_lo e_hi V : ℝ) : Prop where
  pos : 0 < nsq ψ
  lo : e_lo * nsq ψ ≤ qform (hamiltonian L) ψ
  hi : qform (hamiltonian L) ψ ≤ e_hi * nsq ψ
  var : nsq (hamiltonian L *ᵥ ψ) * nsq ψ - qform (hamiltonian L) ψ ^ 2 ≤ V * nsq ψ ^ 2

/-- The conclusion of a certificate at length `L`: the ground level `m₀` is a minimum of the
spectrum, `lower ≤ E₀ ≤ upper`, and the weight of `ψ` outside the ground state is at most
`w ‖ψ‖²`. -/
def Certified (L : ℕ) (ψ : (Fin L → Fin 3) → ℂ) (lower upper w : ℝ) : Prop :=
  ∃ m₀, (∀ m, spectrum L m₀ ≤ spectrum L m) ∧ lower ≤ spectrum L m₀ ∧ spectrum L m₀ ≤ upper ∧
    nsq ψ - eigWeight (hamiltonian_isHermitian L) ψ m₀ ≤ w * nsq ψ

/-- The seed at 56 sites behind the gap `Δ_L > 3/20`. -/
abbrev Seed56 : Prop := SeedBounds spectrum 56 (667 / 32) 83823633e-10 16132177e-9

variable {p L : ℕ} {a t e_lo e_hi V b w : ℝ} {ψ : (Fin L → Fin 3) → ℂ}

/-- One step of the chain as a lower bound on the spectrum at length `L`. -/
theorem lower_step (hseed : Seed56) (hL : 56 ≤ L) (hLe : Even L) (hp : 2 ≤ p) (hpL : p ≤ L)
    (hpe : Even p) (ha : ∀ m, a ≤ spectrum p m) (hψ : TrialBounds L ψ e_lo e_hi V)
    (ht : e_hi - (L : ℝ) / p * a ≤ t) (htΔ : t < 3 / 20) (hb : b ≤ e_lo - V / (3 / 20 - t))
    (m : Fin L → Fin 3) : b ≤ spectrum L m :=
  hb.trans (lowerBound_of_certificate hp hpL hpe hLe (by norm_num)
    (gapGT_three_twentieths hseed hL hLe) ha hψ.pos hψ.lo hψ.hi hψ.var ht htΔ m)

/-- One step of the chain as a certificate at length `L`. -/
theorem certified_step (hseed : Seed56) (hL : 56 ≤ L) (hLe : Even L) (hp : 2 ≤ p) (hpL : p ≤ L)
    (hpe : Even p) (ha : ∀ m, a ≤ spectrum p m) (hψ : TrialBounds L ψ e_lo e_hi V)
    (ht : e_hi - (L : ℝ) / p * a ≤ t) (htΔ : t < 3 / 20) (hb : b ≤ e_lo - V / (3 / 20 - t))
    (hw : V / (3 / 20 * (3 / 20 - t)) ≤ w) : Certified L ψ b e_hi w := by
  obtain ⟨m₀, hmin, hlow, hup, hwt⟩ := certificate hp hpL hpe hLe (by norm_num)
    (gapGT_three_twentieths hseed hL hLe) ha hψ.pos hψ.lo hψ.hi hψ.var ht htΔ
  exact ⟨m₀, hmin, hb.trans hlow, hup,
    hwt.trans (mul_le_mul_of_nonneg_right hw hψ.pos.le)⟩

/-! ### 56 sites, from the ring of 16 sites -/

section L56

variable {ψ : (Fin 56 → Fin 3) → ℂ}

/-- Every eigenvalue of the ring of 56 sites is at least `-78.485975`. -/
theorem lower_56 (hseed : Seed56) (h16 : ∀ m, -22446808e-6 ≤ spectrum 16 m)
    (hψ : TrialBounds 56 ψ (-78.48300990) (-78.48300989) 0.0004359335) (m : Fin 56 → Fin 3) :
    -78.485975 ≤ spectrum 56 m := by
  have e56 : Even 56 := by decide
  have e16 : Even 16 := by decide
  have h1 : ∀ m, (-78.489312 : ℝ) ≤ spectrum 56 m :=
    lower_step (t := 0.080819) hseed le_rfl e56 (by norm_num) (by norm_num) e16 h16 hψ
      (by norm_num) (by norm_num) (by norm_num)
  have h2 : ∀ m, (-78.486044 : ℝ) ≤ spectrum 56 m :=
    lower_step (t := 0.006303) hseed le_rfl e56 (by norm_num) le_rfl e56 h1 hψ
      (by norm_num) (by norm_num) (by norm_num)
  have h3 : ∀ m, (-78.485977 : ℝ) ≤ spectrum 56 m :=
    lower_step (t := 0.003035) hseed le_rfl e56 (by norm_num) le_rfl e56 h2 hψ
      (by norm_num) (by norm_num) (by norm_num)
  exact lower_step (t := 0.002968) hseed le_rfl e56 (by norm_num) le_rfl e56 h3 hψ
    (by norm_num) (by norm_num) (by norm_num) m

/-- **56 sites.** `-78.485975 ≤ E₀(56) ≤ -78.48300989`, and the weight of the trial vector
outside the ground state is at most `0.01977`. -/
theorem certified_56 (hseed : Seed56) (h16 : ∀ m, -22446808e-6 ≤ spectrum 16 m)
    (hψ : TrialBounds 56 ψ (-78.48300990) (-78.48300989) 0.0004359335) :
    Certified 56 ψ (-78.485975) (-78.48300989) 0.01977 :=
  certified_step (t := 0.002968) hseed le_rfl (by decide) (by norm_num) le_rfl (by decide)
    (lower_56 hseed h16 hψ) hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

end L56

/-! ### Longer rings, each from the previous one -/

/-- **64 sites**, from the lower bound at 56 sites. -/
theorem certified_64 {ψ : (Fin 64 → Fin 3) → ℂ} (hseed : Seed56)
    (h56 : ∀ m, -78.485975 ≤ spectrum 56 m)
    (hψ : TrialBounds 64 ψ (-89.69485729) (-89.69485728) 0.0004964121) :
    Certified 64 ψ (-89.698244) (-89.69485728) 0.02258 :=
  certified_step (t := 0.003400) hseed (by norm_num) (by decide) (by norm_num) (by norm_num)
    (by decide) h56 hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **128 sites**, from the lower bound at 64 sites. -/
theorem certified_128 {ψ : (Fin 128 → Fin 3) → ℂ} (hseed : Seed56)
    (h64 : ∀ m, -89.698244 ≤ spectrum 64 m)
    (hψ : TrialBounds 128 ψ (-179.38970947) (-179.38970946) 0.0009915583) :
    Certified 128 ψ (-179.396633) (-179.38970946) 0.04616 :=
  certified_step (t := 0.006779) hseed (by norm_num) (by decide) (by norm_num) (by norm_num)
    (by decide) h64 hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **256 sites**, from the lower bound at 64 sites. -/
theorem certified_256 {ψ : (Fin 256 → Fin 3) → ℂ} (hseed : Seed56)
    (h64 : ∀ m, -89.698244 ≤ spectrum 64 m)
    (hψ : TrialBounds 256 ψ (-358.77941893) (-358.77941892) 0.0019831166) :
    Certified 256 ψ (-358.793954) (-358.77941892) 0.09690 :=
  certified_step (t := 0.013558) hseed (by norm_num) (by decide) (by norm_num) (by norm_num)
    (by decide) h64 hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **512 sites**, from the lower bound at 64 sites. -/
theorem certified_512 {ψ : (Fin 512 → Fin 3) → ℂ} (hseed : Seed56)
    (h64 : ∀ m, -89.698244 ≤ spectrum 64 m)
    (hψ : TrialBounds 512 ψ (-717.55883785) (-717.55883784) 0.0039662331) :
    Certified 512 ψ (-717.591114) (-717.55883784) 0.21518 :=
  certified_step (t := 0.027115) hseed (by norm_num) (by decide) (by norm_num) (by norm_num)
    (by decide) h64 hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **1024 sites**, from the lower bound at 64 sites. -/
theorem certified_1024 {ψ : (Fin 1024 → Fin 3) → ℂ} (hseed : Seed56)
    (h64 : ∀ m, -89.698244 ≤ spectrum 64 m)
    (hψ : TrialBounds 1024 ψ (-1435.11767570) (-1435.11767569) 0.0079324662) :
    Certified 1024 ψ (-1435.200504) (-1435.11767569) 0.55219 :=
  certified_step (t := 0.054229) hseed (by norm_num) (by decide) (by norm_num) (by norm_num)
    (by decide) h64 hψ (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- The lower bound at 64 sites that the longer rings use, from the certificate at 64 sites. -/
theorem lower_64 {ψ : (Fin 64 → Fin 3) → ℂ} (hseed : Seed56)
    (h56 : ∀ m, -78.485975 ≤ spectrum 56 m)
    (hψ : TrialBounds 64 ψ (-89.69485729) (-89.69485728) 0.0004964121) (m : Fin 64 → Fin 3) :
    -89.698244 ≤ spectrum 64 m := by
  obtain ⟨m₀, hmin, hlow, -, -⟩ := certified_64 hseed h56 hψ
  exact hlow.trans (hmin m)

/-! ### Every longer ring -/

/-- **Ground energy per site, all lengths.** Every eigenvalue of every even ring of `L ≥ 56`
sites is at least `-78.485975 L / 56`: the ground energy per site is at least `-1.4015353`
uniformly in the length. (The value in the thermodynamic limit is `≈ -1.401484`.) -/
theorem energy_per_site_lower {ψ : (Fin 56 → Fin 3) → ℂ} (hseed : Seed56)
    (h16 : ∀ m, -22446808e-6 ≤ spectrum 16 m)
    (hψ : TrialBounds 56 ψ (-78.48300990) (-78.48300989) 0.0004359335) {L : ℕ} (hL : 56 ≤ L)
    (hLe : Even L) (m : Fin L → Fin 3) : -1.4015353 * (L : ℝ) ≤ spectrum L m := by
  have h := mul_le_spectrum (by norm_num) hL (by decide) hLe (lower_56 hseed h16 hψ) m
  have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
  have : (-1.4015353 : ℝ) * L ≤ (L : ℝ) / (56 : ℕ) * (-78.485975) := by
    push_cast
    nlinarith
  exact this.trans h

/-! ### The composed chain

The theorems above take the lower bound at the previous length as a hypothesis. Here the chain is
composed: the only hypotheses are the seed, the bound on the ring of 16 sites, and the trial
bounds at 56 sites, at 64 sites, and at the length of the conclusion. The lower bound on `E₀(L)`
for `L ≥ 128` is the one given by monotonicity from 64 sites, which is sharper than the
variance bound at that length. -/

/-- A sharper lower bound on the spectrum improves a certificate. -/
theorem Certified.of_lower {L : ℕ} {ψ : (Fin L → Fin 3) → ℂ} {lower lower' upper w : ℝ}
    (h : Certified L ψ lower upper w) (hl : ∀ m, lower' ≤ spectrum L m) :
    Certified L ψ lower' upper w := by
  obtain ⟨m₀, hmin, -, hup, hw⟩ := h
  exact ⟨m₀, hmin, hl m₀, hup, hw⟩

/-- The three inputs common to every length: the seed, the ring of 16 sites, and the trial
bounds at 56 and 64 sites. -/
structure ChainInputs (ψ₅₆ : (Fin 56 → Fin 3) → ℂ) (ψ₆₄ : (Fin 64 → Fin 3) → ℂ) : Prop where
  seed : Seed56
  ring16 : ∀ m, -22446808e-6 ≤ spectrum 16 m
  trial56 : TrialBounds 56 ψ₅₆ (-78.48300990) (-78.48300989) 0.0004359335
  trial64 : TrialBounds 64 ψ₆₄ (-89.69485729) (-89.69485728) 0.0004964121

variable {ψ₅₆ : (Fin 56 → Fin 3) → ℂ} {ψ₆₄ : (Fin 64 → Fin 3) → ℂ}

theorem ChainInputs.lower_56 (h : ChainInputs ψ₅₆ ψ₆₄) (m : Fin 56 → Fin 3) :
    -78.485975 ≤ spectrum 56 m :=
  SpinOneHeisenberg.lower_56 h.seed h.ring16 h.trial56 m

theorem ChainInputs.lower_64 (h : ChainInputs ψ₅₆ ψ₆₄) (m : Fin 64 → Fin 3) :
    -89.698244 ≤ spectrum 64 m :=
  SpinOneHeisenberg.lower_64 h.seed h.lower_56 h.trial64 m

/-- **64 sites, composed.** -/
theorem ChainInputs.certified_64 (h : ChainInputs ψ₅₆ ψ₆₄) :
    Certified 64 ψ₆₄ (-89.698244) (-89.69485728) 0.02258 :=
  SpinOneHeisenberg.certified_64 h.seed h.lower_56 h.trial64

/-- **128 sites, composed.** -/
theorem ChainInputs.certified_128 (h : ChainInputs ψ₅₆ ψ₆₄) {ψ : (Fin 128 → Fin 3) → ℂ}
    (hψ : TrialBounds 128 ψ (-179.38970947) (-179.38970946) 0.0009915583) :
    Certified 128 ψ (-179.396488) (-179.38970946) 0.04616 :=
  (SpinOneHeisenberg.certified_128 h.seed h.lower_64 hψ).of_lower fun m ↦ by
    have := mul_le_spectrum (by norm_num) (by norm_num : 64 ≤ 128) (by decide) (by decide)
      h.lower_64 m
    norm_num at this ⊢; linarith

/-- **256 sites, composed.** -/
theorem ChainInputs.certified_256 (h : ChainInputs ψ₅₆ ψ₆₄) {ψ : (Fin 256 → Fin 3) → ℂ}
    (hψ : TrialBounds 256 ψ (-358.77941893) (-358.77941892) 0.0019831166) :
    Certified 256 ψ (-358.792976) (-358.77941892) 0.09690 :=
  (SpinOneHeisenberg.certified_256 h.seed h.lower_64 hψ).of_lower fun m ↦ by
    have := mul_le_spectrum (by norm_num) (by norm_num : 64 ≤ 256) (by decide) (by decide)
      h.lower_64 m
    norm_num at this ⊢; linarith

/-- **512 sites, composed.** -/
theorem ChainInputs.certified_512 (h : ChainInputs ψ₅₆ ψ₆₄) {ψ : (Fin 512 → Fin 3) → ℂ}
    (hψ : TrialBounds 512 ψ (-717.55883785) (-717.55883784) 0.0039662331) :
    Certified 512 ψ (-717.585952) (-717.55883784) 0.21518 :=
  (SpinOneHeisenberg.certified_512 h.seed h.lower_64 hψ).of_lower fun m ↦ by
    have := mul_le_spectrum (by norm_num) (by norm_num : 64 ≤ 512) (by decide) (by decide)
      h.lower_64 m
    norm_num at this ⊢; linarith

/-- **1024 sites, composed.** -/
theorem ChainInputs.certified_1024 (h : ChainInputs ψ₅₆ ψ₆₄) {ψ : (Fin 1024 → Fin 3) → ℂ}
    (hψ : TrialBounds 1024 ψ (-1435.11767570) (-1435.11767569) 0.0079324662) :
    Certified 1024 ψ (-1435.171904) (-1435.11767569) 0.55219 :=
  (SpinOneHeisenberg.certified_1024 h.seed h.lower_64 hψ).of_lower fun m ↦ by
    have := mul_le_spectrum (by norm_num) (by norm_num : 64 ≤ 1024) (by decide) (by decide)
      h.lower_64 m
    norm_num at this ⊢; linarith

end CertifiedGroundStates.SpinOneHeisenberg
