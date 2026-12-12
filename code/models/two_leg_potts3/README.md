# Two-leg 3-state quantum Potts ladder

This directory certifies uniform spectral gap lower bounds for the periodic two-leg 3-state
quantum Potts ladder in a transverse field across six paramagnetic points
$g \in \{8, 7, 6, 5, 9/2, 17/4\}$, generalizing `two_leg_tfim` from $q = 2$ to $q = 3$.
All six points use coupled odd-seed Rayleigh–Ritz bounds at $n_0 = 3$ rungs ($L = 3$ complete
verified spectra plus $L = 6$ sparse Ritz upper bounds across all 16 real symmetry blocks),
covering **every even ring length $L \ge 4$ rungs** ($N \ge 8$ sites). The odd-seed positivity
of the spatial transfer operator (`HasSpatialMomentBoundsAll`) and all six gap theorems are
formalized in Lean 4 directly in the physical computational basis (`Leaderboard.Models.TwoLegPotts3`,
`Leaderboard.Records.TwoLegPotts3`).

| parameter | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $g = 8$ | $(3, 5/16)$ | $7.040913$ | every even $L \ge 4$ rungs |
| $g = 7$ | $(3, 3/8)$ | $5.719804$ | every even $L \ge 4$ rungs |
| $g = 6$ | $(3, 7/16)$ | $4.055951$ | every even $L \ge 4$ rungs |
| $g = 5$ | $(3, 9/16)$ | $2.281383$ | every even $L \ge 4$ rungs |
| $g = 9/2$ | $(3, 5/8)$ | $1.365891$ | every even $L \ge 4$ rungs |
| $g = 17/4$ | $(3, 5/8)$ | $0.855866$ | every even $L \ge 4$ rungs |

## Model

The periodic two-leg 3-state quantum Potts ladder of $L$ two-qutrit rungs ($N = 2L$ sites,
rung Hilbert space dimension $d = 9$, computational basis $|a, b\rangle$ with $a, b \in \{0, 1, 2\}$)
at transverse field $g > 0$ has Hamiltonian

```math
H_L(g) = -\sum_{j=1}^L \sum_{m=1}^{2} \big(Z_{j,m} Z_{j+1,m}^\dagger + Z_{j,m}^\dagger Z_{j+1,m}\big)
  - \sum_{j=1}^L \big(Z_{j,1} Z_{j,2}^\dagger + Z_{j,1}^\dagger Z_{j,2}\big)
  - g \sum_{j=1}^L \big(X_{j,1} + X_{j,1}^\dagger + X_{j,2} + X_{j,2}^\dagger\big),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i / 3}$) and
$X |a\rangle = |(a + 1) \bmod 3\rangle$, with periodic boundary conditions $Z_{L+1,m} = Z_{1,m}$.
Lengths $L$ count rungs ($N = 2L$ qutrit sites).

## Reflection positivity

In the physical computational basis with trivial internal reflection $F = I_9$, exact reflection
positivity holds with zero basis change:

```math
-h_{\mathrm{bond}} = 2(C_1 \otimes I)^{\otimes 2} + 6(C_2 \otimes I)^{\otimes 2}
  + 2(I \otimes C_1)^{\otimes 2} + 6(I \otimes C_2)^{\otimes 2},
```

with $C_1 = \mathrm{diag}(1, -1/2, -1/2)$, $C_2 = \mathrm{diag}(0, 1/2, -1/2)$, and real
symmetric on-site rung term $o = -(2 C_1 \otimes C_1 + 6 C_2 \otimes C_2) - g((X + X^\dagger) \otimes I + I \otimes (X + X^\dagger))$.
The exact rational RP identity is verified over `Rational{BigInt}` via `verify_rp` in
`src/TwoLegPotts3.jl`, `check.jl`, and `test/runtests.jl`, and proved in Lean 4 as
`Leaderboard.Models.TwoLegPotts3.bond_eq`.

Moreover, for every $g \ge 0$ and $0 \le \tau \le 1/2$, the first-order on-site Trotter matrix
$W = I_9 - \tau o$ is entrywise nonnegative (diagonal entries $1 + 2\tau$ or $1 - \tau \ge 1/2$,
off-diagonal entries $0$ or $\tau g \ge 0$) and the diagonal inter-rung Trotter factor expands as
a sum of 16 real symmetric outer products. Hence the Trotter spatial transfer matrix factors as
$T_M = A^\dagger A \succeq 0$ for every $L \ge 1$, proving `HasSpatialMomentBoundsAll` in
`Leaderboard.Models.TwoLegPotts3.hasSpatialMomentBoundsAll` and validating the odd seed length
$n_0 = 3$ rungs.

## Seeds and certified bounds

All six points use coupled odd-seed Rayleigh–Ritz bounds at $n_0 = 3$ rungs (complete verified
3-rung spectrum + 6-rung sparse Ritz bounds, defect padding $10^{-8}$, covering every even
$L \ge 4$ rungs):

| $g$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound $\ge$ | chain bound $>$ | Lean 4 bound $>$ | $\Delta_{6\text{-rung}}$ (Ritz) |
|---|---|---:|---:|---:|---:|---:|---:|
| $8$ | $5/16$ | 0.007560678530584 | 0.04512708880492 | $7.040913$ | $7.035844$ | $7.040734$ | $20.7468$ |
| $7$ | $3/8$ | 0.011984346412343 | 0.045896240345536 | $5.719804$ | $5.715581$ | $5.719655$ | $17.7086$ |
| $6$ | $7/16$ | 0.019564386446418 | 0.062392369121829 | $4.055951$ | $4.052331$ | $4.055823$ | $14.6562$ |
| $5$ | $9/16$ | 0.03725566049505 | 0.089218879165873 | $2.281383$ | $2.278567$ | $2.281284$ | $11.5794$ |
| $9/2$ | $5/8$ | 0.05248287871986 | 0.119923379522992 | $1.365891$ | $1.364623$ | $1.365801$ | $10.0254$ |
| $17/4$ | $5/8$ | 0.060473113749677 | 0.145130259307269 | $0.855866$ | $0.855232$ | $0.855776$ | $9.2424$ |

## Reproduce

Run from the repository root with Julia 1.12 (`--project=code/julia`) and `OPENBLAS_NUM_THREADS=1`:

- Generate all six certificates, 6-rung partial spectra, and `results/summary.json` (measured:
  3 min 11.7 s, 1.58 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_potts3/certify.jl
  ```
- Fast certificate verification (recomputes 3-rung spectra, checks pinned 6-rung Ritz files;
  measured: 46.5 s, 1.47 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_potts3/check.jl
  ```
- Full spectral and 6-rung Ritz replay (measured: 4 min 06.8 s, 1.96 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_potts3/check.jl --full
  ```
- Unit tests (23 assertions; measured: 32.2 s, 1.20 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_potts3/test/runtests.jl
  ```

## What is rigorous

- **Exact rational arithmetic (`Rational{BigInt}`):** The local bond and on-site matrices in the
  physical basis, the commuting $\mathbb{Z}_2$ symmetries `LEG_SWAP` and `CHARGE_CONJ`, the exact
  reflection-positivity identity `verify_rp`, the doubling chain (`Recurrence.rational_gap_chain`),
  and the Lean 4 `ChainCertificate.Valid` proofs (`decide +kernel`).
- **Verified spectral and Rayleigh–Ritz enclosures (`VerifiedSpectra`, `RitzBounds`):** Complete
  3-rung spectra and 6-rung sparse Rayleigh–Ritz upper bounds are enclosed under the IEEE
  binary64 rounding model (round-to-nearest, gradual underflow, standard $\gamma_n$ dot-product
  bound valid for any summation order and FMA) with BLAS residual/orthogonality bounds,
  Cauchy interlacing (Lanczos is never trusted), and `IntervalArithmetic` $\log Z$ and doubling
  bounds.
- **Lean 4 formalization:** `Leaderboard.Models.TwoLegPotts3` proves the physical-basis `RPRing`
  structure (`bond_eq`) and the all-lengths transfer positivity (`hasSpatialMomentBoundsAll`),
  and `Leaderboard.Records.TwoLegPotts3` proves all six `RPRing.seededAll` theorems using only
  the standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostic only:** `scripts/scan.jl` and the `numerical_gap` column
  ($\Delta_{6\text{-rung}}$) are unverified floating-point diagnostics.

## Layout

- `IDEAS.md`: Route analysis memo written before computation.
- `README.md`: Model summary, certified bounds, and reproduction instructions.
- `src/TwoLegPotts3.jl`: Model definition, symmetries, exact RP certificate, and Ritz helpers
  (hash-pinned in `results/certificate_*.json`).
- `certify.jl`: Generates all six certificates, 6-rung partial spectra, and `results/summary.json`
  (hash-pinned).
- `check.jl`: Verifies stored certificates, SHA-256 of pinned partial spectra, and `summary.json`,
  with `--full` fresh 6-rung Ritz replay (hash-pinned).
- `scripts/scan.jl`: Floating-point seed scan across $g$ at $n_0 = 3$ rungs.
- `test/runtests.jl`: Unit tests for symmetries, RP identity, $1 - \tau o \ge 0$, classical
  $g = 0$ exact spectrum, symmetry-blocked vs unblocked spectrum match, and certificate check.
- `results/` (`../../../data/models/two_leg_potts3/`): 6 `certificate_g*_n3.json` files,
  6 `partial_g*_L6.json` files, and `summary.json`.
