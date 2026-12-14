# Spin-1 XXZ chain in a staggered field

This module certifies uniform spectral gaps and unique ground states for the periodic
antiferromagnetic spin-1 XXZ chain in a staggered longitudinal field $h > 0$ across the XY
($\Delta = 0$), Haldane ($\Delta = 1/2$), and Ising Néel ($\Delta = 2, 3$) anisotropy regimes at
19 parameter points for every even ring length $L \ge 6$ sites. Each certificate uses coupled
half-length $n_0 = 6$ seeds (complete verified 6-site spectrum plus rigorous 12-site
Rayleigh–Ritz upper bounds via `CertifiedGaps.RitzBounds`), and every point has a companion
physical-frame Lean 4 theorem in `Leaderboard.Records.SpinOneXXZStaggeredField`. Route analysis:
[`IDEAS.md`](IDEAS.md).

| $(\Delta, h)$ | seed $(n_0 \text{ sites}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| 19 points across $`\Delta \in \{0, 1/2, 2, 3\}`$ | $`(6,\; 3/2\text{ to }12)`$ | $0.057103$ ($`\Delta = 1/2, h = 5/4`$) to $3.766798$ ($`\Delta = 3, h = 1`$) | every even $L \ge 6$ sites |

## Model

Each unit cell is a single spin-1 site ($d = 3$). On a periodic ring of $L$ sites with
$\Delta \ge 0$ and $h > 0$,

```math
H_L = \sum_{j=1}^L \bigl(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\bigr)
      - h \sum_{j=1}^L (-1)^j S_j^z.
```

Lengths $L$ and $n_0$ count sites, and the $L = 2$ ring retains both periodic bonds. In the $S^z$
basis $\{|+1\rangle, |0\rangle, |-1\rangle\}$, writing $\tilde{X} = \sqrt{2}\,S^x$,
$\tilde{A} = i\sqrt{2}\,S^y$, and $S^z = \mathrm{diag}(1, 0, -1)$ gives exact integer matrices.
Applying the orthogonal sublattice $\pi$-rotation $R_1 = e^{i\pi S^y} = \mathrm{antidiag}(1, -1, 1)$
(`ROT1`) on every odd site of an even ring negates $S^x, S^z$ and fixes $i S^y$, mapping $H_L$
unitarily to the translation-invariant 1-site ring `rotated_model(Δ, h)` with bond
$`h_{\mathrm{rot}} = -\frac{1}{2}(\tilde{X}\otimes\tilde{X} + \tilde{A}\otimes\tilde{A}) - \Delta S^z\otimes S^z`$
and on-site term $o_{\mathrm{rot}} = -h S^z$. `frame_identity` verifies this exact equivalence on
two-site cells over `Rational{BigInt}` via `RingModels.is_frame_change`. Conserved mod-2 $|S^z|$
parity (`charge = [1, 0, 1]`, `modulus = 2`), site translations, and trivial lattice reflection
`ID3` split the 12-site ring ($3^{12} = 531{,}441$ states) into 14 real symmetric blocks of maximum
dimension 22,218.

## Reflection positivity

In the rotated 1-site frame (zero shift, trivial internal reflection $F = I_3$), the bond satisfies
the exact rational identity for every $\Delta \ge 0$:

```math
-h_{\mathrm{rot}} = \frac{1}{2}\,\tilde{X} \otimes \tilde{X}
                  + \frac{1}{2}\,\tilde{A} \otimes \tilde{A}
                  + \Delta\, S^z \otimes S^z,
```

with real symmetric $\tilde{X}, S^z$, real antisymmetric $\tilde{A}$, nonnegative rational weights
(dropping $S^z$ at $\Delta = 0$), and real symmetric on-site term $o_{\mathrm{rot}} = -h S^z$.
`RingModels.verify_rp` checks this over `Rational{BigInt}` in `certify.jl`, `check.jl`, and
`test/runtests.jl`. In Lean 4, `Leaderboard.Models.SpinOneXXZStaggeredField` defines this 1-site
`RPRing` and proves `physicalHamiltonian_eq` and `physicalSpectrum_eq` equating the physical
complex $S^z$-basis spectrum to `(model Δ h).spectrum` on every even ring $L$.

## Seeds and certified bounds

Every point uses coupled half-length seeds at $n_0 = 6$ sites: complete verified 6-site spectrum
(max eigenvalue radius $3.85 \times 10^{-11}$) and rigorous 12-site Rayleigh–Ritz upper bounds on
10 levels per symmetry block (`partial_D<Δ>_h<h>_L12.json`), combined via `coupled_seed_bounds`
with a $10^{-8}$ upward defect pad (`PAD`) to absorb run-to-run LAPACK radius jitter. Headline
interval bounds are `interval_bound_decimal` rounded down to 6 decimals.

| $\Delta$ | $h$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Lean 4 bound $\Delta_L >$ | 12-site Lanczos gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $4$ | $9/4$ | $1.510 \times 10^{-3}$ | $6.127 \times 10^{-3}$ | $1.886829$ | $1.886804$ | $3.7627$ |
| $0$ | $3$ | $5/2$ | $6.660 \times 10^{-3}$ | $2.766 \times 10^{-2}$ | $1.079546$ | $1.079524$ | $2.6954$ |
| $0$ | $5/2$ | $23/8$ | $1.766 \times 10^{-2}$ | $5.565 \times 10^{-2}$ | $0.662207$ | $0.662187$ | $2.1473$ |
| $0$ | $2$ | $7/2$ | $5.585 \times 10^{-2}$ | $1.359 \times 10^{-1}$ | $0.190205$ | $0.190189$ | $1.5854$ |
| $1/2$ | $3$ | $17/8$ | $2.161 \times 10^{-3}$ | $9.870 \times 10^{-3}$ | $1.775142$ | $1.775116$ | $3.6946$ |
| $1/2$ | $2$ | $5/2$ | $1.184 \times 10^{-2}$ | $4.093 \times 10^{-2}$ | $0.903296$ | $0.903274$ | $2.5739$ |
| $1/2$ | $3/2$ | $23/8$ | $3.604 \times 10^{-2}$ | $9.901 \times 10^{-2}$ | $0.409559$ | $0.409539$ | $1.9732$ |
| $1/2$ | $5/4$ | $27/8$ | $7.245 \times 10^{-2}$ | $1.632 \times 10^{-1}$ | $0.057103$ | $0.057086$ | $1.6549$ |
| $2$ | $1$ | $7/4$ | $1.951 \times 10^{-3}$ | $9.278 \times 10^{-3}$ | $2.193339$ | $2.193307$ | $4.5115$ |
| $2$ | $1/2$ | $15/8$ | $4.876 \times 10^{-3}$ | $1.857 \times 10^{-2}$ | $1.656757$ | $1.656728$ | $3.8779$ |
| $2$ | $1/4$ | $17/8$ | $1.440 \times 10^{-2}$ | $3.471 \times 10^{-2}$ | $1.118627$ | $1.118601$ | $3.5258$ |
| $2$ | $1/8$ | $7/2$ | $3.492 \times 10^{-2}$ | $6.879 \times 10^{-2}$ | $0.444033$ | $0.444017$ | $2.7996$ |
| $2$ | $1/16$ | $55/8$ | $6.624 \times 10^{-2}$ | $1.282 \times 10^{-1}$ | $0.099008$ | $0.099000$ | $1.4002$ |
| $3$ | $1$ | $3/2$ | $3.465 \times 10^{-4}$ | $1.528 \times 10^{-3}$ | $3.766798$ | $3.766760$ | $6.6159$ |
| $3$ | $1/2$ | $3/2$ | $9.331 \times 10^{-4}$ | $3.755 \times 10^{-3}$ | $3.159019$ | $3.158982$ | $6.0414$ |
| $3$ | $1/4$ | $19/8$ | $3.288 \times 10^{-3}$ | $6.583 \times 10^{-3}$ | $1.707815$ | $1.707791$ | $5.7417$ |
| $3$ | $1/8$ | $17/4$ | $6.909 \times 10^{-3}$ | $1.378 \times 10^{-2}$ | $0.776910$ | $0.776897$ | $2.9201$ |
| $3$ | $1/16$ | $31/4$ | $1.279 \times 10^{-2}$ | $2.544 \times 10^{-2}$ | $0.343580$ | $0.343572$ | $1.4601$ |
| $3$ | $1/32$ | $12$ | $3.411 \times 10^{-2}$ | $6.735 \times 10^{-2}$ | $0.131681$ | $0.131676$ | $0.7301$ |

In the gapless XY ($\Delta = 0$) and Haldane ($\Delta = 1/2$) regimes, $h = 3/2$ and $h = 1$
respectively lie outside the coupled $n_0 = 6$ admissibility boundary. In the Ising Néel regime
($\Delta = 2, 3$), the Néel gap allows certification down to $h = 1/16$ and $h = 1/32$. Every
point above has a companion 14-step physical-frame Lean 4 theorem in
`Leaderboard.Records.SpinOneXXZStaggeredField`.

## Reproduce

From the repository root, using Julia 1.12 in the shared core environment with
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/spin1_xxz_staggered_field/certify.jl       # 8 m 52 s
julia --project=code/julia code/models/spin1_xxz_staggered_field/check.jl         # 2 m 40 s (fast)
julia --project=code/julia code/models/spin1_xxz_staggered_field/check.jl --full  # 7 m 36 s
julia --project=code/julia code/models/spin1_xxz_staggered_field/test/runtests.jl # 57 s (52 tests)
julia --project=code/julia code/models/spin1_xxz_staggered_field/scripts/scan.jl  # diagnostic scan
```

Measured wall times are on a shared 2-core ARM Linux machine with single-threaded OpenBLAS.

## What is rigorous

- **Exact arithmetic (`Rational{BigInt}`):** the sublattice rotation `ROT1`, `frame_identity` on
  two-site cells (hence on every even ring), the rotated-frame RP identity (`RingModels.verify_rp`),
  the mod-2 $|S^z|$ parity charge and lattice reflection, the exact rational doubling chain, and
  the Lean 4 14-step chains (`decide +kernel`).
- **IEEE binary64 + BLAS rounding model & interval arithmetic:** the 6-site complete spectrum is
  enclosed by `CertifiedGaps.VerifiedSpectra.verified_eigen` under IEEE binary64 round-to-nearest
  with gradual underflow and a priori $\gamma_{N+8}$ Frobenius dot-product bounds (valid for any
  summation order and FMA), followed by Ostrowski/polar-factor and Weyl bounds. The 12-site low
  levels are upper-bounded by `CertifiedGaps.RitzBounds.partial_ring_spectrum` (Courant–Fischer
  Rayleigh–Ritz bounds with rigorous a priori $\gamma_n$ residual/Gram bounds; Lanczos vectors are
  untrusted proposers), combined with `coupled_seed_bounds` using $P_{\mathrm{s}}(6, \beta) \le 1$,
  interval-arithmetic $\log Z$, upward $10^{-8}$ defect padding, and `certified_gap_bound`.
- **Fast vs. full verification:** `check.jl` re-verifies source hashes (`SOURCES`), stored model,
  params, `frame_identity`, exact RP identity, fresh 6-site complete spectrum, SHA-256 of the
  stored 12-site Ritz bounds (`partial_D*_h*_L12.json`), exact chain, and interval bound (trusting
  the stored 12-site Ritz bounds). `check.jl --full` recomputes all 12-site Ritz bounds from
  scratch and requires fresh defect enclosures not to exceed the stored padded ones.
- **Floating-point only (not used in any proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  12-site Lanczos reference gaps in the table, and the negative scan points.

## Layout

Stored certificates and partial spectra live in
[`data/models/spin1_xxz_staggered_field/`](../../../data/models/spin1_xxz_staggered_field/); this
directory's `results/` is a relative symlink to that canonical directory.

- `src/SpinOneXXZStaggered.jl`: rotated 1-site and physical 2-site exact rational `RingModel`
  constructors, `frame_identity`, `rotated_rp`, `doubled_ring_bounds`, path helpers, and `SOURCES`.
- `src/points.jl`: the 19-point table `POINTS` (kept outside `SOURCES`).
- `certify.jl`, `check.jl`: coupled-seed generator and fast/`--full` checker.
- `scripts/scan.jl`: floating-point coupled $n_0 = 6$ diagnostic scan.
- `test/runtests.jl`: exact rotation/RP tests, $L = 2, 4$ complex $S^z$ ED cross-checks, and
  $L = 6$ Ritz bound verification.
- `IDEAS.md`: route analysis and outcome memo.
- `results/certificate_D<Δ>_h<h>_n6.json`: 19 core-format coupled-seed gap certificates.
- `results/partial_D<Δ>_h<h>_L12.json`: 19 SHA-256-pinned 12-site Rayleigh–Ritz partial spectra.
