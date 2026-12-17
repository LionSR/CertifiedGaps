# Quantum XYZ chain in a magnetic field

We certify uniform spectral gaps and unique ground states for the periodic spin-1/2 XYZ chain in a
uniform longitudinal magnetic field at 12 genuinely anisotropic, interacting parameter points with
$J_x = -1$, $J_y = 1/2$, $J_z \in \{-1/4, -1/2, -1\}$, and $h \in \{1/4, 1/2, 3/4, 1, 3/2\}$. Every
certificate uses complete verified spectra at $n_0 = 8$ ($L = 8, 16$ sites) through the shared core
(`CertifiedGaps.GapCertificates.certify_point`) and has a companion 14-step Lean 4 theorem in
`Leaderboard.Records.XYZField`, proving a uniform gap for every even ring length $L \ge 8$ sites.
Decimal bounds below are rounded **down**; exact rationals are stored in `results/`.

| parameter $(J_z, h)$ at $J_x = -1, J_y = 1/2$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(-1/4,\ 3/2)$ | $(8, 17/8)$ | $1.612896$ | every even $L \ge 8$ sites |
| $(-1/4,\ 1)$ | $(8, 5/2)$ | $0.697470$ | every even $L \ge 8$ sites |
| $(-1/4,\ 3/4)$ | $(8, 25/8)$ | $0.177276$ | every even $L \ge 8$ sites |
| $(-1/2,\ 3/2)$ | $(8, 15/8)$ | $2.279594$ | every even $L \ge 8$ sites |
| $(-1/2,\ 1)$ | $(8, 2)$ | $1.297765$ | every even $L \ge 8$ sites |
| $(-1/2,\ 3/4)$ | $(8, 9/4)$ | $0.760812$ | every even $L \ge 8$ sites |
| $(-1/2,\ 1/2)$ | $(8, 23/8)$ | $0.080482$ | every even $L \ge 8$ sites |
| $(-1,\ 3/2)$ | $(8, 3/2)$ | $3.671157$ | every even $L \ge 8$ sites |
| $(-1,\ 1)$ | $(8, 13/8)$ | $2.590447$ | every even $L \ge 8$ sites |
| $(-1,\ 3/4)$ | $(8, 13/8)$ | $1.971984$ | every even $L \ge 8$ sites |
| $(-1,\ 1/2)$ | $(8, 7/4)$ | $1.247001$ | every even $L \ge 8$ sites |
| $(-1,\ 1/4)$ | $(8, 17/8)$ | $0.207098$ | every even $L \ge 8$ sites |

## Model

In Pauli normalization on a periodic ring of $L$ spin-1/2 sites (one site per unit cell, so $L$
and $n_0$ count sites),

```math
H_L = \sum_{j=1}^L \big(J_x X_j X_{j+1} + J_y Y_j Y_{j+1} + J_z Z_j Z_{j+1}\big)
  - h \sum_{j=1}^L Z_j,
\qquad J_x \le 0,\quad J_y \ge 0,\quad J_z \le 0,\quad h > 0.
```

Setting $J_z = 0$ recovers the free-fermion XY chain in a field (`code/models/xy_field/`), whose
gap at $(J_x, J_y) = (-1, 1/2)$ closes at $h_c = |J_x + J_y| = 1/2$. Setting $J_y = -J_x$ restores
a staggered $U(1)$ symmetry equivalent (after an odd-site $\pi$-rotation about $y$) to the
antiferromagnetic XXZ chain in a staggered field. All 12 certified points sit at
$(J_x, J_y) = (-1, 1/2)$ with $J_z < 0$ and $h > 0$, where the model has neither free-fermion
solvability nor $U(1)$ symmetry; in particular, $(-1/2, 1/2)$ and $(-1, 1/4)$ certify uniform gaps
at and below the $J_z = 0$ critical field $h = 1/2$.

The core `RingModel` (`xyz_model` in `src/XYZField.jl`) works directly in the physical $Z$ basis
using the exact real identity $Y \otimes Y = -(iY) \otimes (iY)$ with real antisymmetric
$iY = \begin{pmatrix}0 & 1 \\ -1 & 0\end{pmatrix}$. It conserves the $\mathbb{Z}_2$ spin-parity
charge `charge = [0, 1]`, `modulus = 2` and lattice reflection `reflection = I` (the bond is real
symmetric and swap-invariant), splitting the $2^{16} = 65{,}536$ states of the 16-site ring into 18
real symmetric blocks of dimension at most $2{,}068$.

## Reflection positivity

In the physical $Z$ basis, with no basis change and no internal cell reflection ($F = I$),

```math
-h_{\mathrm{bond}} = (-J_x)\, X \otimes X + J_y\, (iY) \otimes (iY) + (-J_z)\, Z \otimes Z,
\qquad o = -h Z,
```

where $X$, $iY$, and $Z$ are exact integer matrices (symmetric, antisymmetric, and symmetric,
respectively), $o$ is real symmetric, and the weights $(-J_x, J_y, -J_z)$ are nonnegative
rationals. `xyz_rp` checks this identity over `Rational{BigInt}` via
`CertifiedGaps.RingModels.rp_certificate` and `verify_rp` in both `certify.jl` and `check.jl`.
The Lean 4 model `Leaderboard.Models.XYZField.model` formalizes the same `RPRing (Fin 2) (Fin 3)`
and proves `bondMatrix_eq` and `oc_eq` matching the complex Pauli Hamiltonian.

## Seeds and certified bounds

All 12 points use complete verified spectra at $n_0 = 8$ ($L = 8$ and $L = 16$). Every 16-site
eigenvalue enclosure radius is at most $4.61 \times 10^{-8}$. The table lists the exact rational
seed defects (`eps_s`, `eps_t` in `results/summary.json`), the 48-step interval bound
(`certified_gap_bound`, rounded down), the exact rational chain bound (`rational_gap_chain`), the
14-step Lean 4 bound (`Leaderboard.Records.XYZField`, $\Delta_L > \log r / \beta_0$), and the
16-site exact-diagonalization gap $\Delta_{16}$ (diagnostic only).

| $(J_z, h)$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | gap $\ge$ (interval) | gap $>$ (chain) | gap $>$ (Lean 4) | $\Delta_{16}$ (ED) |
|---|---|---:|---:|---:|---:|---:|---:|
| $(-1/4, 3/2)$ | $17/8$ | $8.42950 \times 10^{-3}$ | $1.03501 \times 10^{-2}$ | $1.612896$ | $1.611405$ | $1.612870$ | $2.8650$ |
| $(-1/4, 1)$ | $5/2$ | $5.25498 \times 10^{-2}$ | $3.77109 \times 10^{-2}$ | $0.697470$ | $0.696836$ | $0.697447$ | $1.7859$ |
| $(-1/4, 3/4)$ | $25/8$ | $1.51634 \times 10^{-1}$ | $5.39586 \times 10^{-2}$ | $0.177276$ | $0.177149$ | $0.177258$ | $1.2245$ |
| $(-1/2, 3/2)$ | $15/8$ | $3.62086 \times 10^{-3}$ | $4.53737 \times 10^{-3}$ | $2.279594$ | $2.277904$ | $2.279564$ | $3.7537$ |
| $(-1/2, 1)$ | $2$ | $1.97108 \times 10^{-2}$ | $2.21709 \times 10^{-2}$ | $1.297765$ | $1.296181$ | $1.297737$ | $2.6112$ |
| $(-1/2, 3/4)$ | $9/4$ | $5.53064 \times 10^{-2}$ | $3.71913 \times 10^{-2}$ | $0.760812$ | $0.760108$ | $0.760787$ | $1.9954$ |
| $(-1/2, 1/2)$ | $23/8$ | $1.78776 \times 10^{-1}$ | $5.31890 \times 10^{-2}$ | $0.080482$ | $0.080413$ | $0.080463$ | $1.3290$ |
| $(-1, 3/2)$ | $3/2$ | $8.80449 \times 10^{-4}$ | $1.48514 \times 10^{-3}$ | $3.671157$ | $3.666933$ | $3.671119$ | $5.5834$ |
| $(-1, 1)$ | $13/8$ | $4.25404 \times 10^{-3}$ | $4.46083 \times 10^{-3}$ | $2.590447$ | $2.588498$ | $2.590413$ | $4.3535$ |
| $(-1, 3/4)$ | $13/8$ | $1.07077 \times 10^{-2}$ | $1.26392 \times 10^{-2}$ | $1.971984$ | $1.970035$ | $1.971950$ | $3.6643$ |
| $(-1, 1/2)$ | $7/4$ | $3.42344 \times 10^{-2}$ | $2.70100 \times 10^{-2}$ | $1.247001$ | $1.246096$ | $1.246969$ | $2.8808$ |
| $(-1, 1/4)$ | $17/8$ | $1.61047 \times 10^{-1}$ | $5.57408 \times 10^{-2}$ | $0.207098$ | $0.206912$ | $0.207072$ | $1.9115$ |

At $n_0 = 8$, smaller fields outside this table ($h = 1/2$ at $J_z = -1/4$, $h = 1/4$ at
$J_z = -1/2$, and $h = 1/8$ at $J_z = -1$) have no admissible direct seed and would require
larger rings ($n_0 \ge 10$).

## Reproduce

From the repository root, with Julia 1.12 in the shared core environment and
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/xyz_field/certify.jl          # all 12 points (~21 min)
julia --project=code/julia code/models/xyz_field/check.jl            # fast check (~22 s)
julia --project=code/julia code/models/xyz_field/check.jl --full     # + L = 8, 16 replay (~21 min)
julia --project=code/julia code/models/xyz_field/test/runtests.jl    # 58 unit tests (~32 s)
julia --project=code/julia code/models/xyz_field/scripts/scan.jl     # floating-point scan
```

Measured on a 2-core aarch64 Linux host (Julia 1.12.7, `OPENBLAS_NUM_THREADS=1`): `certify.jl`
took 20 m 47 s wall (1.35 GB peak RSS, ~102 s per point), `check.jl` took 22.5 s (1.09 GB peak
RSS), `check.jl --full` took 20 m 31 s (1.35 GB peak RSS), and `test/runtests.jl` passed 58/58
assertions in 31.8 s.
Lean 4 verification (`lake build Leaderboard.Records.XYZField Leaderboard`,
`lake exe leaderboard_audit home_page/_data/lean_records.json`, and `leanchecker` on all three
new modules) completes in under one minute when Mathlib is cached.

## What is rigorous

- **Rigorous (relative to the trusted base):** the exact reflection-positivity identity in
  `Rational{BigInt}`; the exact $\mathbb{Z}_2$-parity, momentum, and lattice-reflection symmetry
  reduction summing to $2^L$ states; every eigenvalue enclosure of the 8- and 16-site rings via
  `CertifiedGaps.VerifiedSpectra.verified_eigen` under the IEEE binary64 + BLAS rounding model
  (round-to-nearest, gradual underflow, standard $\gamma_{N+8}$ dot-product bound valid for any
  summation order and FMA, Frobenius norms, Ostrowski/polar-factor and Weyl bounds); outward-rounded
  $\log Z$ interval enclosures over complete spectra; exact rational seed defects; and both the
  48-step interval bound (`certified_gap_bound`) and exact rational doubling chain
  (`rational_gap_chain`). The 14-step Lean 4 theorems in `Leaderboard.Records.XYZField` depend only
  on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`) and the two seed purity
  inequalities at $(8, \beta_0)$.
- **Fast vs. full verification:** `check.jl` verifies model-local source hashes (`src/XYZField.jl`,
  `certify.jl`, `check.jl`), exact model/RP/seed/parameter equality against `src/XYZField.jl`,
  the exact RP factorization, the exact rational chain, the interval bound, and `results/summary.json`.
  `check.jl --full` additionally rebuilds and re-verifies every 8- and 16-site block spectrum from
  scratch and checks that the fresh seed defects do not exceed the stored ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$, and the
  16-site ED reference gaps $\Delta_{16}$.

## Layout

Stored results live in [`data/models/xyz_field/`](../../../data/models/xyz_field/); this
directory's `results/` is a relative symlink to that canonical location.

| path | role |
|---|---|
| `IDEAS.md` | route analysis memo and outcome |
| `README.md` | model summary, seeds, bounds, and reproduction instructions |
| `certify.jl` | generates all 12 certificates and `results/summary.json` |
| `check.jl` | verifies all 12 certificates and `results/summary.json` (`--full` replays spectra) |
| `src/XYZField.jl` | exact Pauli model, exact RP certificate, parameter points, and helpers |
| `scripts/scan.jl` | floating-point seed and gap scan across $(J_z, h)$ (diagnostic only) |
| `test/runtests.jl` | unit and regression tests (complex bond, RP/LDL, dense ED, free-fermion limit, stored checks) |
| `results/certificate_*.json` | core-format certificates for each parameter point |
| `results/summary.json` | compact summary of all 12 certified points |

Model-local source files (`src/XYZField.jl`, `certify.jl`, `check.jl`) are SHA-256 pinned in each
certificate's `metadata.source_sha256`; core hashes are recorded under `metadata.core_sha256` as
provenance only. No other files are hash-pinned.
