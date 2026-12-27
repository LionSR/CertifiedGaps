# Numerical renormalization methods that prove theorems

Working directory of a new direction: turn DMRG and tensor RG from numerical methods into
methods whose output is a theorem. This file is the route memo and the status log. Everything
below is labeled as proved in Lean, certified by computer, floating-point evidence, or plan.

Surveys of the three libraries and of the literature are in
`supplementary/rigorous-rg/survey/` (`certifiedgaps.md`, `tnlean.md`, `lgtlean.md`,
`literature.md`).

## Where the literature stands (checked 2026-12-27, see `literature.md`)

- Rigorous tensor RG exists only near trivial fixed points: high temperature (Kennedy–Rychkov
  2107.11464; computer-assisted, Ebel–Kennedy–Rychkov 2506.03247, 2D Ising for `β ≤ 0.12`), low
  temperature (2210.06669), 3D high temperature (Ebel 2401.04229). No rigorous critical fixed
  point, no rigorous exponent. All of these avoid truncation; all numerical TRG truncates
  without a proved bound.
- Rigorous DMRG: the algorithms of Landau–Vazirani–Vidick and Arad–Landau–Vazirani–Vidick are
  formalized in TNLean, but they are a priori algorithms conditional on a gap. No published
  pipeline turns the output of an ordinary DMRG run on a generic (non-frustration-free) chain
  into a theorem about the true ground state.
- Meurice's roadmap (2612.06189) has no theorem and names no mechanism for its hard step.

## Route 1 (active): a certified gap makes DMRG output a theorem

**Observation.** A variational state `ψ` with energy `E` and variance `σ²`, a gap `Δ` and
`x = E - E₀` satisfy `x (Δ - x) ≤ σ²`. The quadratic has two branches; an a priori lower bound
`ℓ ≤ E₀` with `E - ℓ ≤ t < Δ` selects the lower one and gives

    E - σ²/(Δ - t) ≤ E₀ ≤ E,        1 - |⟨ψ₀|ψ⟩|² ≤ σ²/(Δ (Δ - t)).

The three inputs come from three different places:

| input | source | status |
|---|---|---|
| gap `Δ`, uniform in the ring length | spacetime bootstrap of this repository | proved in Lean from certified seeds |
| branch selection `ℓ` | reflection positivity gives `E₀(kn) ≥ k E₀(n)` for even `n`; `E₀(n)` of a small ring from a Collatz–Wielandt bound (the Hamiltonian is stoquastic after a sublattice rotation, so one matrix–vector product with a positive vector bounds `E₀(n)` from below) | plan |
| `E`, `σ²` of a matrix-product state | exact or interval contraction of `⟨H⟩`, `⟨H²⟩` | plan (integer MPS energies are already kernel-checked for the spin-1 ring) |

**Proved in Lean** (`RigorousRG/GapVariance.lean`, axioms `propext`, `Classical.choice`,
`Quot.sound`): `RigorousRG.exists_certificate_of_gapGT`, the displayed bounds for any Hermitian
matrix whose spectrum satisfies `CertifiedGaps.GapGT`.

**Why the branch selection is the point.** The purities of the bootstrap are scale-free: they
carry no absolute energy. Without `ℓ` a state concentrated on excited states passes the
variance test. The required accuracy is `E - ℓ < Δ` in total energy, not per site.

**Honest limit.** At fixed bond dimension `σ²` and `E - ℓ` grow linearly with the ring length
`N`, so each certificate covers a finite window of `N`. The window for the spin-1 ring is
estimated below; statements in the thermodynamic limit need a local argument (open).

**First target.** Spin-1 Heisenberg ring with the explicit bond-dimension-26 integer trial state
of the upstream certificate, gap `Δ > 0.1501` (even `N ≥ 56`). Floating-point evidence
(`scripts/`, Float64, not certificates):

- Collatz–Wielandt is tight to rounding after ~40 power iterations: `E₀(n)/n` = −1.4057963450
  (`n = 12`), −1.4039381071 (`n = 14`), −1.4029254551 (`n = 16`); offsets from
  `e_∞ ≈ −1.401484` are 4.3·10⁻³, 2.5·10⁻³, 1.4·10⁻³.
- The trial state has `σ²/N ≈ 7.75·10⁻⁶`: `σ² = 4.96·10⁻⁴` at `N = 64`, `E = −89.694857`.
- Budget at `N = 64`: `ℓ = 4 E₀(16)`, `t ≈ 0.0924 < Δ`, so `E − E₀ ≤ 8.6·10⁻³`; feeding this
  back as a new `ℓ` gives `E − E₀ ≤ 3.3·10⁻³` and weight outside the ground state `≤ 0.022`.
- **The certificate bootstraps along doubling**: `E₀(2N) ≥ 2 E₀(N)` turns the enclosure at `N`
  into the branch selection at `2N`. Estimated bounds on the weight outside the ground state:
  0.022, 0.046, 0.097, 0.22 at `N = 64, 128, 256, 512`; the induction stops near `N = 1024`
  for this bond dimension.

**Status of the theorem** (`RigorousRG/SpinOneTrial.lean`, standard axioms). Lean proves: if
(i) the 56-site purity seed holds, (ii) every eigenvalue of the 16-site ring is `≥ −22.446808`,
and (iii) a vector `ψ` on `L` sites has the stated energy and variance bounds, then

| `L` | `E₀(L)` lower | `E₀(L)` upper | weight of `ψ` outside the ground state `≤` |
|---|---|---|---|
| 56 | −78.485975 | −78.48300989 | 0.01977 |
| 64 | −89.698244 | −89.69485728 | 0.02258 |
| 128 | −179.396633 | −179.38970946 | 0.04616 |
| 256 | −358.793954 | −358.77941892 | 0.09690 |
| 512 | −717.591114 | −717.55883784 | 0.21518 |
| 1024 | −1435.200504 | −1435.11767569 | 0.55219 |

Status of the three hypotheses:

- (i) is the existing computer-certified seed of `data/models/blbq_lifted_seed` (point
  `theta_0`), a `sorry`-free hypothesis here.
- (ii) exact-integer Collatz–Wielandt over all `3¹⁶` basis states
  (`scripts/cw_certify_spin1.jl`); completed with zero violations in all
  sectors (`results/cw_spin1_n16.log`; floating point only proposes the positive vector, the
  inequality is checked in `Int128` without rounding). The Lean hypothesis is
  about `spectrum 16` in the Cartesian basis; the script works in the `S^z` basis after a
  sublattice rotation. The unitary equivalence is standard but not formalized here.
- (iii) for the bond-dimension-26 integer trial state: exact integers
  (`results/spin1_trial_moments.json`), decimal bounds checked in exact rationals
  (`scripts/certificate_chain.jl`). Not kernel-checked; the identification of the Lean vector
  `ψ` with the matrix-product state is not formalized.

Open on this route: kernel-check (iii); formalize the basis change in (ii); a bound on local
observables from the weight bound; a trial state of larger bond dimension (the bounds scale as
`σ²/Δ²` and the certified `Δ = 0.15` is well below the true gap `≈ 0.41`); the thermodynamic
limit.

**Second target.** The same for the Ising chain at `g = 1/4`, `h = 1/20`, where the gap is
proved inside Lean, so that the whole statement is kernel-checked.

## Route 2 (explored, partly negative): tensor RG with a proved error per truncated step

**Setting.** Stack a tensor `A[l,r,u,d]` on itself vertically into `B`, truncate the doubled
horizontal bond with a projector `P`, `Q = 1 − P`. Write `z = Z^{1/V}` per coarse site, `z_P` for
the truncated network (what HOTRG computes) and `z_Q` for the network with `Q` on every bond.

**Statement supported by the evidence below (not yet written as a proof, not in Lean).** If
(a) the transfer matrix across a column of sites is positive semidefinite (reflection positivity
through sites), and (b) the row transfer matrices with `P` or with `Q` on every bond are
symmetric (true when `P` commutes with the reflection of the two layers), then on a torus with an
even number of coarse rows

    z_P − z_Q ≤ z ≤ z_P + z_Q .

Sketch: write `1 = P + Q` on every bond; with `M = V†V`, Hölder in the horizontal direction and
Hölder for symmetric matrices in the vertical direction bound each mixed term by the product of
the homogeneous ones, so `Z ≤ (z_P + z_Q)^V`; the same with `P = 1 − Q` gives the other side.

**What the computer says** (all Float64, `scripts/`):

- `chessboard_falsify.jl`: my first version of the claim assumed only reflection *symmetry* of
  the tensor. **That version is false**: 65–105 violations per 1000 random symmetric tensors on
  2×2, 4×2, 2×4 tori. With tensors satisfying (a): 0 violations in 15 000 trials on tori 4×2,
  2×4, 2×2, 3×2 (bond dimension 2 and 3), and the ratio `|z − z_P| / z_Q` reaches 1.0000, so the
  inequality is sharp.
- (a) is preserved by the truncation in the stacking direction (`W†MW`), so stacking in one
  direction only (squaring the row transfer matrix as a matrix-product operator) is covered at
  every step. `strip_doubling_ising.jl` does this for critical 2D Ising. **The bound is then
  useless**: `z_Q / z_P` is 0.1–0.35 at bond dimension 8–16 and the enclosure is lost. Reason:
  the all-`Q` network puts the column transfer matrix in its next eigenvectors, whose eigenvalue
  is comparable to the largest on a short circumference. The chessboard bound is first order in
  an `ℓ¹`-type discarded mass, while the true HOTRG error is second order.
- `hotrg_bound_ising.jl` (isotropic HOTRG, alternating directions, crude bound
  `z_Q ≤ ‖QBQ‖_HS`): the enclosure contains Onsager's value at bond dimension 4, 8, 12 (width
  3·10⁻³ at 12). **This is not covered by the statement**: after a truncation in one direction,
  positivity (a) in the other direction requires the projector itself to be reflection positive,
  which the HOSVD projector is not in general.

**Structure found.** On the doubled bond `V ⊗ V ≅ End(V)` the layer swap is the transpose,
reflection-positive bond operators are completely positive maps (the two-layer density matrix
`ρ` is one, in Kraus form), and a projector preserves reflection positivity in both directions
iff it is a completely positive orthogonal projector, i.e. a conditional expectation onto a
`*`-subalgebra of `End(V)`. So "reflection-positive HOTRG" would coarse-grain the bond *algebra*.
Whether such truncations are accurate enough is open.

**Assessment.** A rigorous a posteriori bound for a truncated tensor-RG step exists in this
form, but it is weak, and it does not reach the isotropic scheme. Making it second order (so that
it sees the discarded weight rather than its square root) is the real problem. Parked; route 1
has priority.

## Foundations (30%)

- Formalize Ebel–Kennedy–Rychkov Theorem 3.1 (monotone master function, Key Lemma 2.4, one
  finite interval check): the first machine-checked tensor-RG theorem. Not started.

## Layout

- `RigorousRG/`: Lean library (`lake build RigorousRG`, opt-in).
- `README.md`: this memo.
