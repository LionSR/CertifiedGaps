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

Remaining for a theorem: (a) Collatz–Wielandt at `n = 16` in interval arithmetic; (b) exact or
Arb enclosures of `E`, `σ²` (the sum over separations is one power of the block-triangular
matrix `[[T, E_h], [0, T]]`); (c) Lean: Collatz–Wielandt lemma, `E₀(kn) ≥ k E₀(n)` from
reflection positivity, the assembled statement.

**Second target.** The same for the Ising chain at `g = 1/4`, `h = 1/20`, where the gap is
proved inside Lean, so that the whole statement is kernel-checked.

## Route 2 (queued): tensor RG with a proved error per truncated step

Replacing a tensor `A` by a truncation changes the partition function by a multilinear
telescoping sum. The Hilbert–Schmidt contraction bound controls it only relative to `‖A‖^N`,
which is why the rigorous results sit at trivial fixed points. Idea to test: for
reflection-positive tensors the chessboard estimate bounds every mixed network by the product
of the pure free energies, which is the correct seminorm at any temperature. Status: idea, no
computation.

## Foundations (30%)

- Formalize Ebel–Kennedy–Rychkov Theorem 3.1 (monotone master function, Key Lemma 2.4, one
  finite interval check): the first machine-checked tensor-RG theorem. Not started.

## Layout

- `RigorousRG/`: Lean library (`lake build RigorousRG`, opt-in).
- `README.md`: this memo.
