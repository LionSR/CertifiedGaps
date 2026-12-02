# 3-state quantum Potts chain

This module certifies uniform spectral gaps for the 3-state quantum Potts chain across six
paramagnetic transverse fields $`g \in \{4, 3, 5/2, 2, 7/4, 13/8\}`$ above the self-dual critical
point $g_c = 1$, each with a unique ground state, for every even ring length $L \ge 2$ sites.
The certificates are produced by the shared core (`CertifiedGaps.GapCertificates.certify_point`)
using **coupled half-length seeds** at $n_0 = 6$ sites: the complete verified spectrum of the
6-site ring, rigorous Rayleigh–Ritz upper bounds on the low levels of the 12-site ring (core
`RitzBounds`), and the verified spectral gaps of the 2- and 4-site rings (`finite_bridge`).
Method and scans: [`METHOD.md`](METHOD.md); route analysis: [`IDEAS.md`](IDEAS.md).

| $g$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| 4 | $(6, 1)$ | 5.967840321 | every even $L \ge 2$ |
| 3 | $(6, 39/32)$ | 3.593756568 | every even $L \ge 2$ |
| 5/2 | $(6, 11/8)$ | 2.399475702 | every even $L \ge 2$ |
| 2 | $(6, 27/16)$ | 1.182177751 | every even $L \ge 2$ |
| 7/4 | $(6, 2)$ | 0.530554601 | every even $L \ge 2$ |
| 13/8 | $(6, 75/32)$ | 0.103518638 | every even $L \ge 2$ |

## Model

Each unit cell is a single three-level site ($d = 3$, local basis
$`\{|0\rangle, |1\rangle, |2\rangle\}`$).
On a periodic ring of $L$ sites (lengths $L$ count sites; the $L = 2$ ring retains both periodic
bonds per the core convention),

```math
H_L = -\sum_{j=1}^L \bigl(Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1}\bigr)
      - g \sum_{j=1}^L \bigl(X_j + X_j^\dagger\bigr),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i/3}$) and
$X|a\rangle = |a + 1 \bmod 3\rangle$. Equivalently, in the real computational basis, the bond
term is diagonal, $`h_{j,j+1} = -(3\delta_{\sigma_j, \sigma_{j+1}} - 1)`$, and the on-site term
is real symmetric, $`o_j = -g (X_j + X_j^\dagger) = -g(3 P_{+,j} - I)`$.

The model is Kramers–Wannier self-dual with a continuous critical point at $g_c = 1$ (central
charge $c = 4/5$, correlation-length exponent $\nu = 5/6$). For $g > 1$ it lies in the gapped
paramagnetic phase with a unique $S_3$-invariant ground state. `Potts3.potts3(g)` constructs the
physical Hamiltonian directly as a real `RingModel` with the exact on-site $\mathbb{Z}_2$ swap
symmetry $S_{12} : |1\rangle \leftrightarrow |2\rangle$ (`symmetries = [SWAP12]`) and lattice
reflection (`reflection = I`), making every momentum block real symmetric. No frame change is
needed.

## Reflection positivity

In the physical computational basis itself, the two real diagonal rational matrices

```math
C_1 = \mathrm{diag}\!\left(1, -\frac{1}{2}, -\frac{1}{2}\right), \qquad
C_2 = \mathrm{diag}\!\left(0, \frac{1}{2}, -\frac{1}{2}\right)
```

with positive rational weights $w_1 = 2$ and $w_2 = 6$ satisfy

```math
-h = 2\, C_1 \otimes C_1 + 6\, C_2 \otimes C_2
```

identically over `Rational{BigInt}`, without any constant shift or frame change ($F = I$), and
the on-site term $o$ is real symmetric with exact rational entries for rational $g$.
`Potts3.potts3_rp` passes these factors and weights to the core `rp_certificate`, whose
`verify_rp` checks the identity over `Rational{BigInt}`; every stored certificate records them
and `check.jl` and `test/runtests.jl` re-verify them.

## Seeds and certified bounds

Coupled half-length seeds at $n_0 = 6$ sites (`RitzSeeds.RITZ_POINTS`, certificates
`results/certificate_g<num>_<den>_n6.json`). By the coupling identity and
$P_{\mathrm{s}}(6, \beta) \le 1$ (reflection positivity at even $n_0$),

```math
\varepsilon_{\mathrm{s}} \ge 1 - \frac{Z_{12}(\beta_0)}{Z_6(\beta_0)^2}, \qquad
\varepsilon_\tau \ge 1 - \frac{Z_{12}(2\beta_0)}{Z_6(\beta_0)^4} \ge 1 - P_\tau(12, \beta_0),
```

with $Z_6$ enclosed from the complete verified 6-site spectrum and $Z_{12}$ bounded below by
Rayleigh–Ritz upper bounds on the lowest 8 levels of each of the 14 real symmetric blocks of the
12-site ring (core `coupled_seed_bounds`). Each stored defect is padded upward by $10^{-8}$
(`defect_padding`, a valid weakening to absorb platform-dependent LAPACK eigenpair radii on the
6-site spectrum).

| $g$ | seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | certified gap $\ge$ (interval) | exact chain bound | $L=2, 4$ bridge $\ge$ | 12-site gap (Lanczos) |
|---|---|---:|---:|---:|---:|---:|---:|
| 4 | $(6, 1)$ | 0.000190847294579 | 0.001136020021927 | 5.967840321 | $> 5.961504929$ | 9.7630874 | 9.7738 |
| 3 | $(6, 39/32)$ | 0.001137552083354 | 0.005438712843762 | 3.593756568 | $> 3.591157432$ | 6.6851079 | 6.7053 |
| 5/2 | $(6, 11/8)$ | 0.003625135689937 | 0.015587951772337 | 2.399475702 | $> 2.397171922$ | 5.1242542 | 5.1516 |
| 2 | $(6, 27/16)$ | 0.016170502633676 | 0.051397685246193 | 1.182177751 | $> 1.181239173$ | 3.5408928 | 3.5715 |
| 7/4 | $(6, 2)$ | 0.041260537343910 | 0.106678430853512 | 0.530554601 | $> 0.530158638$ | 2.7422284 | 2.7632 |
| 13/8 | $(6, 75/32)$ | 0.072044057528026 | 0.160638576243507 | 0.103518638 | $> 0.103434165$ | 2.3438451 | 2.3512 |

The headline is the outward-rounded interval bound `interval_bound_decimal` of
`certified_gap_bound(εₛ, εₜ, β₀)` (rounded down above); `gap_lower_bound` is the slightly
smaller exact rational doubling-chain bound. Both hold for every even $L \ge 6$. Each certificate
also stores `finite_bridge`, outward bounds on the spectral gaps of the $L = 2$ and $L = 4$
rings from their complete verified spectra; both exceed the certified bound (the smaller of the
two, always $L = 4$, is shown above), extending every claim to every even $L \ge 2$. At $g = 8/5$
and $g = 3/2$, coupled $n_0 = 6$ seeds are no longer admissible
($\min \varepsilon_\tau \approx 0.176$ and $0.262$).

## Reproduce

From the repository root, with Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`, in the shared core
environment:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/potts3/certify.jl             # all 6 certificates
julia --project=code/julia code/models/potts3/certify.jl 2//1        # one point
julia --project=code/julia code/models/potts3/check.jl               # fast checker
julia --project=code/julia code/models/potts3/check.jl --full        # + fresh 12-site Ritz bounds
julia --project=code/julia code/models/potts3/test/runtests.jl       # unit and regression tests
julia --project=code/julia code/models/potts3/scripts/scan.jl        # floating-point seed scan
```

Measured run times on a 2-core ARM Linux host (`OPENBLAS_NUM_THREADS=1`, Julia 1.12.7):

- `certify.jl` (all 6 points from scratch): 3 min 00 s wall (~22 s per point after JIT), peak
  RSS 1.42 GB;
- `check.jl` (fast): 28.0 s wall (re-verifies RP, chains, interval bounds, fresh 6-site spectra,
  stored 12-site Ritz bounds, and fresh $L = 2, 4$ bridges);
- `check.jl --full`: 2 min 48 s wall, peak RSS 1.43 GB (recomputes all 14 sparse blocks and fresh
  12-site Ritz bounds for all 6 points and confirms fresh defects lie below the stored padded
  values);
- `test/runtests.jl`: 4,167 assertions passed in 38.2 s wall;
- `scripts/scan.jl`: 3 min 06 s wall, peak RSS 1.32 GB.

## What is rigorous

- **Rigorous:** the exact reflection-positivity identity
  $-h = 2 C_1 \otimes C_1 + 6 C_2 \otimes C_2$ over `Rational{BigInt}`; complete verified spectra
  of the 2-, 4-, and 6-site rings via
  `CertifiedGaps.VerifiedSpectra` (exact symmetry splitting by $S_{12}$ parity and momentum with
  lattice reflection making every block real symmetric, interval-enclosed block entries,
  `verified_eigen` with explicit a priori $\gamma_{N+8}$ binary64 rounding bounds, polar/Ostrowski
  and Weyl enclosures); rigorous Rayleigh–Ritz upper bounds on the lowest 8 levels of each of the
  14 real symmetric blocks of the 12-site ring via `CertifiedGaps.RitzBounds.partial_ring_spectrum`
  (Lanczos trial vectors are never trusted; $\mathrm{fl}(MV)$, $V^{\mathsf T}W$, and
  $V^{\mathsf T}V$ carry a priori $\gamma_n$ bounds, Gershgorin shift, Ostrowski pencil bound,
  and `verified_eigen` on the small Rayleigh quotient); interval-arithmetic $\log Z$ enclosures;
  coupling inequality using $P_{\mathrm{s}}(6, \beta) \le 1$; outward-rounded seed defects padded
  by $10^{-8}$; exact rational doubling chain and interval `certified_gap_bound`; and verified
  $L = 2, 4$ `finite_bridge` gap enclosures. Trusted base: IEEE binary64 round-to-nearest with
  gradual underflow, standard (non-fast-math) BLAS/LAPACK producing finite output,
  `IntervalArithmetic`, and the repository's two-purity theorem.
- **Fast vs. full verification:** `check.jl` checks pinned source hashes (`RitzSeeds.SOURCES`),
  exact model/RP/seed/param equality, exact chain and interval bound, fresh 6-site spectra, fresh
  $L = 2, 4$ bridges, and SHA-256 hashes of `results/partial_g*_L12.json`, trusting the stored
  12-site Ritz bounds as written by `certify.jl`. `check.jl --full` recomputes all 12-site Ritz
  bounds from scratch and requires the fresh defects to be at most the stored padded ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$ and
  level count, the 12-site Lanczos reference gaps, the negative diagnostics at $g = 8/5$ and
  $g = 3/2$, and the literature critical point $g_c = 1$.

## Layout

Stored results live in [`data/models/potts3/`](../../../data/models/potts3/); this directory's
`results/` is a relative symlink to that canonical location.

- `src/Potts3.jl`: physical Hamiltonian, `SWAP12` symmetry, core `RingModel` (`potts3`), and
  exact RP certificate (`potts3_rp`).
- `src/RitzSeeds.jl`: coupled $n_0 = 6$ seed driver (`doubled_ring_bounds`, `finite_bridge`,
  file names, and pinned `SOURCES`).
- `src/ritz_points.jl`: list of certified parameter points `RITZ_POINTS` (unpinned so adding a
  point leaves existing certificates valid).
- `certify.jl`, `check.jl`: certificate generator and standalone checker (pinned in `SOURCES`).
- `scripts/scan.jl`: floating-point screening of $n_0 = 4$ and coupled $n_0 = 6$ seeds.
- `test/runtests.jl`: clock-operator and RP checks, core blocks vs. independent full dense
  Hamiltonian, Ritz bounds and coupled defects on $n_0 = 4$ vs. complete $L = 8$ spectra, and
  bridge/tampering checks.
- `results/certificate_g<num>_<den>_n6.json`: core-format gap certificates.
- `results/partial_g<num>_<den>_L12.json`: stored 12-site Ritz upper bounds (SHA-256 pinned by
  their certificates).
