# Spin-2 Heisenberg chain

[Lean proves](../../lean/CertifiedGaps/SpinTwoHeisenberg/Gap.lean) $E_1(L)-E_0(L)>1/100$
for every even $L\ge512$ under the [hypotheses below](#result). The energies are the two lowest
eigenvalues of the periodic spin-2 Hamiltonian, counted with multiplicity.

**No gap certificate.** The stored certificates bound finite-ring ground energies.

## Model

The Hamiltonian on a periodic ring of $L$ spin-2 sites (local Hilbert-space dimension $d = 5$ per
site; one site per cell, so lengths $L$ count sites; no on-site term) is

```math
H_L = \sum_{j=1}^L \mathbf{S}_j \cdot \mathbf{S}_{j+1}, \qquad \mathbf{S}_j^2 = 6I, \qquad J = 1, \qquad \mathbf{S}_{L+1} = \mathbf{S}_1.
```

A constant energy shift cancels in both purities. Todo and Kato estimate a gap of
$\Delta \approx 0.0892$ and a correlation length of $\xi \approx 49.5$ sites.

## Reflection positivity

Real symmetric traceless $3 \times 3$ matrices form a 5-dimensional real inner-product space
carrying the spin-2 representation, with $S^\alpha = -i G_\alpha$ for real antisymmetric $G_\alpha$
($`\alpha \in \{x, y, z\}`$). This gives the reflection-positive bond decomposition

```math
-\mathbf{S}_j \cdot \mathbf{S}_{j+1} = \sum_\alpha G_\alpha \otimes G_\alpha = \sum_\alpha G_\alpha \otimes \overline{G_\alpha}, \qquad \|G_\alpha\| = 2,
```

with on-site term $o = 0$. Lean verifies the
[change of basis](../../lean/CertifiedGaps/Local/SpinTwoRotation.lean) and the
[bond identities](../../lean/CertifiedGaps/SpinTwoHeisenberg/SzBridge.lean) exactly.
The Julia tests check `real_generators()` and the generator relations in `Float64`. See
[the transfer argument](METHOD.md#why-the-exact-transfer-argument-extends).

## Result

### Hypotheses of the projected trace theorem

The [projected trace](METHOD.md#paper-v-projected-trace) $F_c$ uses an energy shift $c$
per site. For $\kappa=4.761248$, the
[gap theorem](../../lean/CertifiedGaps/SpinTwoHeisenberg/Gap.lean) requires three inputs.

1. **Numerical bounds.** $a\ge4.76124820$, $F_\kappa(256,32)\le1.3588458$ and
   $F_\kappa(256,72)\le1.0717603$. The intended $a$ is the limiting negative ground
   energy per site.
2. **[Trace representations](../../lean/CertifiedGaps/ProjectedCriterion/Criterion.lean).**
   At each positive inverse temperature one nonnegative power sum gives $F_a$ at all
   positive even lengths. Each grid row also has a thermal power sum. Adjacent normalized
   log traces have nonpositive limit superior.
3. **[Spectral weights](../../lean/CertifiedGaps/SpinTwoHeisenberg/TwistBound.lean).**
   For every even $L\ge512$, $E_0(L)+aL\le0$. At all positive inverse temperatures
   the trace counts the ground state and either the first excitation or six weights
   at a common energy at most $E_1(L)+L(1-\cos(\pi/L))\sqrt{22}$.

Lean proves the [shift identity](../../lean/CertifiedGaps/Seed/Limits.lean) and derives
$F_a(256,32)\le1.36$, $F_a(256,72)\le1.068$ and a twist cost of at most $24/L$.
The [Julia replay](METHOD.md#julia-replay) checks the finite calculations using archived
enclosures. The ordinary trace bound at $t=64$ below belongs to a separate argument.

### Ordinary trace and variational bounds

- **Small rings.** At $n=4$ the floating-point estimates require $\beta\ge8.42$ for
  thermal purity and $\beta\le0.0136$ for spatial purity. These ranges do not overlap.
- **Certified finite variational energies** (exact integer or Arb arithmetic, tracked certificates):
  $\mathrm{SU}(2)$-structured periodic MPS trials give a trial energy per bond $< -4.7595$ at
  $D = 24$ ($N = 128, 256, 512$; `results/trial-certificate.json`), $< -4.76122$ at $D = 137$
  (`results/trial-137-certificate.json`), and $< -4.7612463$ at $D = 295$ for $N$ up to 1024
  (`results/trial-295-symmetric-certificate.json`). These are upper bounds on $E_0(N)/N$ only.
- **Conditional one-trace target.** With the $D = 295$ trial, a certified shifted trace
  $\widehat{Z}_{256}(64) \le 1.08$ would give $\Delta_L > 0.003019921$ for every even $L \ge 512$
  (`scripts/one_trace_target.jl`). The analogous $n = 128$, $\beta = 32$ target is ruled out by the
  $D = 137$ trial. The thermal inequality itself is the open step.
- **Thermal upper bounds (open).** Rigorous building blocks exist and are certified on small
  references: Araki–Lieb–Thirring Trotter upper bounds, local MPO norm and squaring certificates,
  polynomial majorants with a certified starting point, operator-error and adjoint trace
  corrections, and charge-preserving generation ([`METHOD.md`](METHOD.md)). None yet produces a
  certified bound at $n = 256$, $\beta = 64$: the furthest 256-site trajectory has two independently
  replayed squarings, at $\beta = 2^{-20}$, with 26 doublings still missing. The October 14 audit
  ([`IDEAS.md`](IDEAS.md)) recommends local gates with final-trace certification next.

## Reproduce

From the repository root, use Julia 1.12 and the pinned Lean toolchain. The Lean build
and scalar regression tests run without the numerical supplement.

```sh
export OPENBLAS_NUM_THREADS=1
lake exe cache get
lake build CertifiedGaps.SpinTwoHeisenberg.Gap CertifiedGaps.SpinTwoHeisenberg.Seed16
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/spin2/test/paper_v.jl
```

For the archive checks, set `D` to the extracted, unmodified `Spin2Proof` directory
containing `SHA256SUMS`. Use the same Julia environment.

```sh
D="$HOME/Downloads/GapProofs/Spin2Proof"
P=code/models/spin2/scripts/paper_v
julia --project=code/julia "$P/run.jl" "$D" bounds
julia --project=code/julia code/models/spin2/test/paper_v.jl "$D"
# Optional full numerical replay, potentially hours
julia --project=code/julia "$P/run.jl" "$D" --full
```

On Apple Silicon the `bounds` run took 4.2 seconds using the archived enclosures.
See [replay coverage](METHOD.md#julia-replay) for the matrix
calculations and compiler requirements.

### Earlier thermal and variational experiments

From the repository root, with Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`; the environment pins
ITensors 0.9.32, ITensorMPS 0.4.2, and Nemo 0.57.0. `check.jl` runs in seconds (`--full` in under a
minute); `test/runtests.jl` includes the ITensors DMRG and thermal-MPO controls (~15–50 min), and
the standalone `test/*.jl` files take 1.5–18 min each.

```sh
julia --startup-file=no --project=code/models/spin2 -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=code/models/spin2 code/models/spin2/test/runtests.jl  # core tests
julia --startup-file=no --project=code/models/spin2 code/models/spin2/check.jl          # tracked certificates
julia --startup-file=no --project=code/models/spin2 code/models/spin2/check.jl --full   # + exact replays
# Standalone test files (each with --project=code/models/spin2): test/trials.jl, variational.jl,
# certificate.jl, thermal_bounds.jl, polynomial_mpo.jl, l2_bounds.jl, mpo_adjoint_flow.jl,
# one_trace.jl; the CertifiedMPO tests run with the core: julia --project=code/julia -e 'using Pkg; Pkg.test()'
```

Commands that work on a fresh clone (they read only tracked files or write new ones):

```sh
# DMRG and thermal-MPO pilots (write results/*.json; floating point):
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/run.jl \
  code/models/spin2/scripts/configs/dmrg-pilot.toml code/models/spin2/results/dmrg-pilot.json
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/run.jl \
  code/models/spin2/scripts/configs/thermal-pilot.toml code/models/spin2/results/thermal-pilot.json
# Exact replay of the D = 24 and D = 137 integer witnesses (as check.jl --full does):
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/certify_trial.jl \
  code/models/spin2/results/trial-replay.json code/models/spin2/results/trial-certificate.json
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/trials/certify_reduced_trial.jl \
  code/models/spin2/results/trial-137-replay.json code/models/spin2/results/trial-137-certificate.json 137 replay
# Thermal starting-point audit of IDEAS.md (exact/Arb, ≈0.5 s after startup):
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/polynomial/audit_thermal_start.jl
# Model-independent scalar targets (the D = 137 witness is tracked):
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/one_trace_target.jl
julia --startup-file=no --project=code/models/spin2 code/models/spin2/scripts/polynomial/polynomial_thermal_targets.jl
```

Everything else under `results/` is gitignored and produced by the drivers themselves, so on a fresh
clone each verifier needs its producer to run first. For example, `scripts/screen.jl` and
`scripts/bootstrap_screen.jl` read the DMRG outputs of `run.jl` (`dmrg-pilot.json`,
`dmrg-refinement.json`, then `seed-screen.json`);
`scripts/trials/{search,refine,polish,analytic,large,preconditioned}_trial.jl` form a chain, each
reading the previous output; and the `verify_*.jl` scripts read witnesses written by the matching
probe (`mpo_norm/certify_mpo_norm.jl` → `mpo-local-norm-certificate-n*-witness.json`,
`squaring/mpo_squaring_probe.jl` and `refine_mpo_squaring.jl` → `mpo-squaring-*-witness.json`,
`polynomial/exact_polynomial_seed.jl` → `polynomial-seed-exact-n*-witness.json`,
`polynomial/polynomial_flow_probe.jl` → `polynomial-*-flow-*.json` and its step witnesses,
`adjoint/trace_correction_probe.jl` and `adjoint/adjoint_trace_probe.jl` → their `*-witness.json`).
[`METHOD.md`](METHOD.md) gives each experiment's exact invocation and parameters; the long runs take
minutes to hours.

## What is rigorous

- **Paper V.** The conditional Lean proof uses standard Lean axioms only. Julia uses exact
  integer and rational scalar checks. Matrix checks also depend on floating-point error
  bounds and two native kernels. The complete matrix replay has not been validated.
- **Exact or interval (trusted base: integer/rational arithmetic and Nemo/FLINT Arb balls with
  outward rounding):**
  - *Variational MPS energy bounds (`src/trial_certificate.jl`, `src/Certificate.jl`):* integer
    contractions ($D = 24$), or reduced $\mathrm{SU}(2)$ blocks in Arb with exact covariance and
    Schur-lemma checks ($D = 137, 295$).
  - *Scalar bootstrap and one-trace targets (`scripts/one_trace_target.jl`):* exact rationals and
    `CertifiedGaps.Recurrence.rational_gap_chain`.
  - *Thermal building blocks:* the Araki–Lieb–Thirring Trotter upper bounds on 4- and 6-site
    references, and every saved MPO norm, squaring, operator-error, and trace-correction witness
    (rational cores, Arb Cholesky or interval residuals; acceptance never uses a floating-point
    eigensolver).
- **Floating point only:** DMRG energies and gaps, thermal-MPO purities, the $\beta$-window screens,
  all optimization and gauge searches (used only to propose rational candidates that the verifiers
  then check from scratch), and the RP identity check in `test/runtests.jl`.
- The ordinary trace bound at $(256,64)$ remains open.
- Several results record SHA-256 hashes of the sources that produced them; format only the files you
  change (`.JuliaFormatter.toml`: margin 100, `for … in`).

## Layout

Stored results live in [`data/models/spin2/`](../../../data/models/spin2/);
this directory's `results/` is a relative symlink to that canonical location.

| path | content |
|---|---|
| [SpinTwoHeisenberg](../../lean/CertifiedGaps/SpinTwoHeisenberg/) | Hamiltonians, seed and conditional gap theorem |
| `scripts/paper_v/`, `test/paper_v.jl` | Julia replay and tests |
| `src/Spin2Gap.jl`, `model.jl`, `exact.jl`, `dmrg.jl`, `thermal.jl` | module `Spin2Gap`: $S = 2$ site type, bonds, Hamiltonian MPO, exact sector spectra, DMRG, thermal curves, provenance |
| `src/Trials.jl`, `src/trial_certificate.jl` | `Spin2Gap.Trials`: $\mathrm{SU}(2)$ trial templates and exact integer energy certificates |
| `src/Variational.jl` | `Spin2Gap.Variational`: reduced variational energies, analytic gradients, optimizers |
| `src/Certificate.jl` | `Spin2Gap.Certificate`: reduced exact/Arb trial certificates |
| `src/ThermalBounds.jl` | `Spin2Gap.ThermalBounds`: rational Trotter-layer thermal upper bounds |
| `src/PolynomialMPO.jl` | `Spin2Gap.PolynomialMPO`: spin-2 polynomial and quartic sum-of-squares seeds |
| `check.jl` | checker of the tracked trial certificates (`--full`: exact replays) |
| `scripts/run.jl`, `scripts/configs/` | DMRG/thermal-MPO runner and its four TOML configurations |
| `scripts/screen.jl`, `bootstrap_screen.jl`, `one_trace_target.jl` | $\beta$-window screen, bootstrap targets, one-trace targets (cited by `code/julia/src/recurrence/rational.jl` and `code/models/spin1/experiments/optimized-spin1-bounds.tex`, so kept at this path) |
| `scripts/certify_trial.jl` | exact $D = 24$ trial certificate; kept at this path because `results/trial-certificate.json` records its SHA-256 (`runner_sha256`) and it resolves `../src`, `../results` from here |
| `scripts/trials/` | trial search, refinement, polishing, analytic and large searches, `certify_reduced_trial.jl` |
| `scripts/mpo_norm/` | MPO norm probe, gauge probe, `certify_mpo_norm.jl`, `verify_mpo_norm.jl` |
| `scripts/squaring/` | `mpo_squaring_probe.jl`, `refine_mpo_squaring.jl`, `verify_mpo_squaring.jl` |
| `scripts/compression/` | four-site references: positive, repeated, Hilbert–Schmidt (`repeated_l2_probe.jl`), and Loewner compression, dense diagnostic |
| `scripts/polynomial/` | polynomial seeds, flows and their verifiers, quartic seeds, gauge screens, thermal targets, degree screen, `audit_thermal_start.jl` |
| `scripts/operator_error/` | operator-error probe and refinement, operator seeds and their verifiers, power screen |
| `scripts/adjoint/` | adjoint flow, adjoint trace probe, Schatten backward refinement, trace correction |
| `scripts/benchmarks/` | Arb product and charge-block benchmarks |
| `test/runtests.jl` and standalone `test/*.jl` | tests (see "Reproduce") |
| `results/trial-certificate.json`, `trial-137-certificate.json`, `trial-295-symmetric-certificate.json` | the tracked certificates; everything else in `results/` is gitignored |

The generic certified-MPO modules developed during this investigation now live in the shared core
under `code/julia/src/CertifiedMPO/`, with their unit tests in `code/julia/test/certified_mpo/`.

Exploratory drivers that no document or test invokes by name, kept because [`METHOD.md`](METHOD.md)
reports their outputs: `scripts/trials/analytic_trial.jl` (`trial-analytic.json`),
`scripts/trials/preconditioned_trial.jl` (`trial-preconditioned.json`),
`scripts/mpo_norm/certify_mpo_norm.jl` (`mpo-local-norm-certificate.json`),
`scripts/squaring/mpo_squaring_probe.jl` (`mpo-squaring-probe.json` and the gauged, capped, blocked,
and small-step variants), `scripts/compression/repeated_compression_probe.jl`
(`repeated-positive-compression.json`), `scripts/compression/dense_compression_diagnostic.jl`
(`dense-compression-diagnostic-n4.json`), `scripts/polynomial/exact_polynomial_seed.jl`
(`polynomial-seed-exact-n*.json`), `scripts/polynomial/certify_schmidt_seed_norm.jl`
(`schmidt-seed-norm-n256.json`), and `scripts/operator_error/refine_operator_error.jl` (refined
operator-error records). None duplicates another script.

Hash pinning: `test/trials.jl` compares the `source_sha256` of `results/trial-certificate.json` with
`src/model.jl`, `src/Trials.jl`, and `src/trial_certificate.jl`, so those three files must not
change. Hash fields recorded by the probes in gitignored results (`runner_sha256`, `source_sha256`,
module hashes) are provenance and are not compared with the checkout.

## History

- October 7–8, 2026: DMRG and thermal pilots, $\mathrm{SU}(2)$ trial search, and the exact
  periodic MPS trial certificates ($D = 24$, $D = 137$, and $D = 295$).
- October 8–11: thermal upper-bound experiments (positive, Hilbert–Schmidt, and spectral
  compression; MPO norms and squaring; polynomial seeds and flows; operator errors; adjoint and
  Schatten trace corrections; charge blocks), documented in [`METHOD.md`](METHOD.md). The generic
  certified MPO toolkit was promoted into the shared core as `CertifiedGaps.CertifiedMPO` (tested in
  `code/julia/test/certified_mpo/`).
- October 11–14: route memo and reproducible thermal-starting-point audit ([`IDEAS.md`](IDEAS.md),
  PR #26).
