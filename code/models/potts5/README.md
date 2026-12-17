# 5-state quantum Potts chain

Uniform spectral-gap certificates and companion physical-basis Lean 4 seeded theorems for the
periodic 5-state quantum Potts chain, the first $q$-state quantum Potts chain with a first-order
quantum phase transition at the Kramers–Wannier self-dual point $g_c = 1$. All six parameter
points use coupled half-length $n_0 = 4$ Rayleigh–Ritz seeds (complete verified 4-site spectrum
plus rigorous 8-site Ritz bounds across all 20 real symmetry blocks) and cover every even ring
length $L \ge 4$ sites.

| $g$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $4$ | $(4, 1/2)$ | `7.871083` | even $L \ge 4$ sites |
| $7/2$ | $(4, 9/16)$ | `6.166988` | even $L \ge 4$ sites |
| $3$ | $(4, 5/8)$ | `4.480075` | even $L \ge 4$ sites |
| $5/2$ | $(4, 23/32)$ | `2.750316` | even $L \ge 4$ sites |
| $9/4$ | $(4, 25/32)$ | `1.840819` | even $L \ge 4$ sites |
| $2$ | $(4, 29/32)$ | `0.834492` | even $L \ge 4$ sites |

## Model

The periodic 5-state quantum Potts chain on a ring of $L$ sites (local dimension $d = 5$) has
Hamiltonian

```math
H_L = -\sum_{j=1}^L \sum_{m=1}^4 Z_j^m (Z_{j+1}^\dagger)^m
      - g \sum_{j=1}^L \sum_{m=1}^4 X_j^m
    = -\sum_{j=1}^L \Bigl(5 \sum_{a=0}^4 P_{a,j} P_{a,j+1} - I\Bigr)
      - g \sum_{j=1}^L (J_{5,j} - I_5),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2, \omega^3, \omega^4)$ ($\omega = e^{2\pi i/5}$),
$X |a\rangle = |a + 1 \bmod 5\rangle$, $P_a = |a\rangle\langle a|$, and $J_5$ is the $5 \times 5$
all-ones matrix. Ring lengths $L$ count sites.

For symmetry-reduced spectral computations, every site is conjugated by the exact unitary 5-point
DFT $\mathcal{F}_{k,a} = \frac{1}{\sqrt{5}} \omega^{ka}$, which maps $H_L$ to the real symmetric
$\mathbb{Z}_5$ Fourier dual model with diagonal on-site term
$o_{\mathrm{dual}} = -g\,\mathrm{diag}(4, -1, -1, -1, -1)$ and integer bond
$h_{\mathrm{dual}} = -\sum_{m=1}^4 X^m \otimes (X^\dagger)^m$. In this basis, exact
$\mathbb{Z}_5$ charge (`[0, 1, 2, 3, 4]` mod 5), charge conjugation $R |k\rangle = |-k \bmod 5\rangle$,
translations, and trivial lattice reflection $I_5$ decompose the 8-site ($5^8 = 390{,}625$-state)
Hamiltonian into 20 real symmetric blocks.

## Reflection positivity

In the unrotated physical computational basis ($F = I_5$, zero frame change, zero constant shift),
let $Q_a = P_a - \frac{1}{5} I_5$ ($Q_a^\top = Q_a$, $\sum_{a=0}^4 Q_a = 0$). Then the bond
interaction satisfies the exact rational identity

```math
-h_{\mathrm{phys}} = 5 \sum_{a=0}^4 P_a \otimes P_a - I_5 \otimes I_5
                   = 5 \sum_{a=0}^4 Q_a \otimes Q_a
```

with real symmetric on-site term $o_{\mathrm{phys}} = -g(J_5 - I_5)$. In the $\mathbb{Z}_5$
Fourier dual basis, the bond also satisfies the exact integer reflected identity
$-h_{\mathrm{dual}} = \sum_{m=1}^4 X^m \otimes (R X^m R)$ with real symmetric involution $R$
($R^2 = I_5$, $R o_{\mathrm{dual}} R = o_{\mathrm{dual}}$). Both identities and the exact
cyclotomic $\mathbb{Q}(\omega_5)$ unitary DFT equivalence (`dft_frame_identity`) are verified in
exact arithmetic in `src/Potts5.jl` and on every run of `check.jl`; the physical-basis `RPRing`
is proved in Lean 4 in `code/leaderboard/Leaderboard/Models/Potts5.lean` (`oc_eq`,
`bondMatrix_eq`).

## Seeds and certified bounds

All six certificates use the exact coupling identity (`GapCertificates.coupled_seed_bounds`) at
$n_0 = 4$ with complete verified 4-site spectra (max eigenvalue radius $2.60 \times 10^{-11}$) and
rigorous 8-site Rayleigh–Ritz upper bounds (`RitzBounds.partial_ring_spectrum`, 12 lowest levels
per block across all 20 real blocks), with seed defects padded upward by $10^{-8}$. Every point
carries a companion 14-step physical-basis Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.Potts5`.

| $g$ | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ upper bound | $\varepsilon_\tau$ upper bound | interval bound $\ge$ | Lean 4 bound $>$ | $\Delta_8$ (Ritz) |
|---|---|---:|---:|---:|---:|---:|
| $4$ | $(4, 1/2)$ | `0.00208229` | `0.00830517` | `7.871083` | `7.870971` | `17.5318` |
| $7/2$ | $(4, 9/16)$ | `0.00377849` | `0.01290398` | `6.166988` | `6.166889` | `14.9618` |
| $3$ | $(4, 5/8)$ | `0.00745337` | `0.02449548` | `4.480075` | `4.479985` | `12.3669` |
| $5/2$ | $(4, 23/32)$ | `0.01737303` | `0.05177151` | `2.750316` | `2.750238` | `9.7308` |
| $9/4$ | $(4, 25/32)$ | `0.02889420` | `0.08116458` | `1.840819` | `1.840747` | `8.3872` |
| $2$ | $(4, 29/32)$ | `0.05349014` | `0.12865604` | `0.834492` | `0.834430` | `7.0162` |

Exact rational seed defects $\varepsilon_{\mathrm{s}}$ and $\varepsilon_\tau$ are stored in each
`results/certificate_g*.json` file.

## Reproduce

Run all commands from the repository root using the shared core environment (`code/julia`):

```sh
# Unit and regression tests (24.1 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/test/runtests.jl

# Fast certificate check: hashes, exact Q(omega_5) DFT, exact RP, fresh L=4 + stored L=8 Ritz (48.1 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/check.jl

# Full replay from scratch including all 8-site Rayleigh-Ritz bounds (2 m 08 s, peak RSS 1.72 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/check.jl --full

# Regenerate all 6 certificates and partial spectra from scratch (2 m 18 s, peak RSS 1.67 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/certify.jl
```

## What is rigorous

- **Exact cyclotomic frame equivalence and reflection positivity:** verified in exact
  `Rational{BigInt}` and cyclotomic $\mathbb{Q}(\omega_5)$ arithmetic (`dft_frame_identity`,
  `physical_rp`, `dual_rp` in `src/Potts5.jl`) and proved directly in the physical computational
  basis in Lean 4 (`Leaderboard.Models.Potts5`).
- **Seed spectra and coupled defect enclosures:** the 4-site spectrum is enclosed completely by
  `VerifiedSpectra.verified_ring_spectrum` (`verified_eigen`), and the lowest 12 levels of each of
  the 20 real 8-site blocks are rigorously bounded above by `RitzBounds.partial_ring_spectrum`
  (Courant–Fischer + Ostrowski/Weyl under the IEEE binary64 rounding model: round to nearest,
  gradual underflow, standard $\gamma_n$ dot-product bound valid for any BLAS summation order and
  FMA; Lanczos is never trusted). Partition-function enclosures and coupled seed defects are
  computed in outward-rounded interval arithmetic (`IntervalArithmetic`).
- **Doubling recurrence and gap bounds:** the 48-step interval bound is computed by
  `CertifiedGaps.certified_gap_bound` and re-verified by `check.jl`; the companion 14-step
  rational chains are checked inside the Lean 4 kernel (`decide +kernel`) in
  `Leaderboard.Chains.Potts5` and `Leaderboard.Records.Potts5`, depending only on Lean's standard
  axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Diagnostics (not certificates):** `scripts/scan.jl` and the $\Delta_8$ Ritz gap estimate
  column above are diagnostics only.

## Layout

| Path | Content |
|---|---|
| `README.md` | Summary, conventions, certified bounds, and reproduction commands |
| `IDEAS.md` | Route analysis memo and outcome |
| `certify.jl` | Certificate and partial-spectrum generator for `POINTS` (hash-pinned) |
| `check.jl` | Standalone checker (`--full` replays all 8-site Ritz bounds; hash-pinned) |
| `src/Potts5.jl` | Physical/dual `RingModel`, exact `Cyc5` DFT check, RP certificates (hash-pinned) |
| `src/points.jl` | List of certified `(g, n0, β0)` points (outside `SOURCES`) |
| `scripts/scan.jl` | Coupled $n_0 = 4$ Ritz seed and 8-site gap diagnostic scan |
| `test/runtests.jl` | Unit tests for exact `Cyc5` DFT, RP, and physical/dual spectral match |
| `results/` | Relative symlink to `../../../data/models/potts5/` holding certificates and Ritz files |
