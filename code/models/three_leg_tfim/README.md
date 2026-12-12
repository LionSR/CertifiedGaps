# Three-leg transverse-field Ising ladder

Certified uniform spectral gaps for the periodic three-leg transverse-field Ising ladder with open
three-spin rungs, using odd coupled half-length seeds at $n_0 = 3$ rungs ($L = 3$ complete verified
spectrum plus $L = 6$ sparse Rayleigh–Ritz lower bounds, $9$ and $18$ spins). Every point is
formalized end-to-end in Lean 4, including the proof that the spatial transfer operator is positive
semidefinite for all $g \ge 0$, which justifies the odd seed length $n_0 = 3$ for every even ring
of $L \ge 4$ rungs ($N = 3L \ge 12$ spins).

| $g$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---:|---|---:|---|
| $10$ | $(3, 13/32)$ | $6.179754$ | even $L \ge 4$ rungs |
| $8$ | $(3, 1/2)$ | $3.854949$ | even $L \ge 4$ rungs |
| $7$ | $(3, 17/32)$ | $2.703906$ | even $L \ge 4$ rungs |
| $6$ | $(3, 5/8)$ | $1.507062$ | even $L \ge 4$ rungs |
| $11/2$ | $(3, 23/32)$ | $0.831789$ | even $L \ge 4$ rungs |
| $21/4$ | $(3, 3/4)$ | $0.398610$ | even $L \ge 4$ rungs |

## Model

The Hamiltonian on a periodic ring of $L$ open three-spin rungs ($N = 3L$ spin-½ sites, local
cell dimension $d = 2^3 = 8$) is

```math
H_L = -\sum_{j=1}^L \sum_{a=1}^3 Z_{j,a} Z_{j+1,a}
  - \sum_{j=1}^L \big(Z_{j,1} Z_{j,2} + Z_{j,2} Z_{j,3}\big)
  - g \sum_{j=1}^L \sum_{a=1}^3 X_{j,a},
\qquad g > 0,
```

with Pauli operators $X, Z$ and periodic boundary conditions $L + 1 \equiv 1$. Ring lengths $L$
and the seed length $n_0$ count three-spin rungs ($N = 3L$ spins). The model forms the quasi-1D
bridge between the two-leg Ising ladder (`code/models/two_leg_tfim/`) and the 2D square-lattice
transverse-field Ising model (`code/models/square_tfim/`).

## Reflection positivity

In the physical computational $Z$ basis, with trivial internal cell reflection $F = I_8$, the
inter-rung bond interaction and on-site rung-plus-field term are

```math
-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2 + Z_3 \otimes Z_3,
\qquad o = -(Z_1 Z_2 + Z_2 Z_3) - g(X_1 + X_2 + X_3),
```

where $Z_1 = Z \otimes I_2 \otimes I_2$, $Z_2 = I_2 \otimes Z \otimes I_2$, and
$Z_3 = I_2 \otimes I_2 \otimes Z$. All three bond factors are exact real symmetric integer
matrices and $o$ is real symmetric, so reflection positivity holds with no basis change. This
exact factorization is verified in Julia by `ExactRP.verify_rp` inside `certify.jl` and `check.jl`,
and formalized in Lean 4 as `Leaderboard.Models.ThreeLegIsing.model`.

Because the on-site Trotter factor $W_\tau = I_8 - \tau o$ is entrywise nonnegative for every
$g \ge 0$ and $0 \le \tau \le 1/2$, and each diagonal bond factor expands as
$`1 + \tau Z_a \otimes Z_a = I_8 \otimes I_8 + (\sqrt{\tau} Z_a) \otimes (\sqrt{\tau} Z_a)`$,
the spatial transfer matrix of the Trotter slice factors as $T_M = A^\dagger A \succeq 0$ for
every $L \ge 1$. Passing to the Trotter limit proves `HasSpatialMomentBoundsAll` at all lengths
in `Leaderboard.Models.ThreeLegIsing.hasSpatialMomentBoundsAll`, allowing the odd seed $n_0 = 3$
via `Leaderboard.RPRing.seededAll` to certify every even $L \ge 4$ rungs.

## Seeds and certified bounds

Each certificate combines the complete verified spectrum of the $3$-rung ring ($d^3 = 512$ states,
decomposed by translation, global spin-flip parity `X ⊗ X ⊗ X`, leg reflection swapping legs 1 and
3, and lattice reflection along the legs) with verified Rayleigh–Ritz lower bounds on the lowest
eigenvalues of the $6$-rung ring ($d^6 = 262,144$ states, 24 real symmetry blocks, largest block
dimension $11,116$, 16 Ritz levels in the $(k = 0, +1, +1)$ ground-state block and 8 in the
remaining 23 blocks). The exact coupling identity bounds $P_\tau(6, \beta_0)$ from
$P_\tau(3, \beta_0)$ and $P_{\mathrm{s}}(3, 2\beta_0)$, with a $10^{-8}$ defect pad for clean
rational rounding. All bounds below are rounded down.

| $g$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Chain $\Delta_L >$ | Lean $\Delta_L >$ | $\Delta_6$ (Ritz) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10$ | $13/32$ | $0.0095880279$ | $0.0322983447$ | $6.179754$ | $6.171956$ | $6.179616$ | $16.4546$ |
| $8$ | $1/2$ | $0.0187603400$ | $0.0537734563$ | $3.854949$ | $3.851782$ | $3.854837$ | $12.4166$ |
| $7$ | $17/32$ | $0.0266821398$ | $0.0823986393$ | $2.703906$ | $2.700925$ | $2.703801$ | $10.3880$ |
| $6$ | $5/8$ | $0.0434273610$ | $0.1165624537$ | $1.507062$ | $1.505795$ | $1.506972$ | $8.3479$ |
| $11/2$ | $23/32$ | $0.0594881595$ | $0.1400566542$ | $0.831789$ | $0.830688$ | $0.831711$ | $7.3211$ |
| $21/4$ | $3/4$ | $0.0685968926$ | $0.1590923895$ | $0.398610$ | $0.398082$ | $0.398535$ | $6.8053$ |

Lean 4 records live in `Leaderboard.Records.ThreeLegIsing` (`g_10`, `g_8`, `g_7`, `g_6`, `g_11_2`,
`g_21_4`).

## Reproduce

Run from the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`:

```sh
# Regenerate all 6 certificates and L=6 partial Ritz spectra (~2 min, ~1.4 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/three_leg_tfim/certify.jl

# Fast verification of exact RP, L=3 complete spectra, stored L=6 Ritz data, seeds, and bounds (~42 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/three_leg_tfim/check.jl

# Full replay including fresh L=6 sparse Rayleigh-Ritz solves (~1 min 46 s, ~1.6 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/three_leg_tfim/check.jl --full

# Unit and regression tests (40/40 pass, ~52 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/three_leg_tfim/test/runtests.jl
```

## What is rigorous

- **Exact algebra:** the reflection-positivity identity
  $-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2 + Z_3 \otimes Z_3$ and real symmetry of
  $o$ are verified in exact rational arithmetic (`ExactRP.verify_rp`) and formalized in Lean 4.
- **Spectral enclosures:** $L = 3$ complete spectra use `CertifiedGaps.VerifiedSpectra` (exact
  block construction, IEEE binary64 + BLAS residual/orthogonality verification with a priori
  $\gamma_n$ rounding bounds, Weyl/polar-factor perturbation enclosures, and interval $\log Z$
  summation). $L = 6$ partition-function lower bounds use `CertifiedGaps.RitzBounds` (sparse
  symmetry-block Lanczos trial vectors with verified Rayleigh–Ritz upper bounds on eigenvalues,
  hence rigorous lower bounds on $Z_6(\beta_0)$ and $Z_6(2\beta_0)$, combined with the exact
  coupling identity for $P_\tau(6, \beta_0)$).
- **Doubling recurrence and odd-seed Lean 4 proofs:** the rational chain and interval gap bounds
  use `CertifiedGaps.Recurrence` and `IntervalArithmetic`; the Lean 4 theorems in
  `Leaderboard.Models.ThreeLegIsing`, `Leaderboard.Chains.ThreeLegIsing`, and
  `Leaderboard.Records.ThreeLegIsing` prove both `HasSpatialMomentBoundsAll` (for all $g \ge 0$)
  and every seeded doubling theorem using only the standard axioms (`propext`, `Classical.choice`,
  `Quot.sound`).
- **Floating-point diagnostics:** `scripts/scan.jl` is a floating-point screening script used only
  to locate admissible $(g, \beta_0)$ points and is not part of the certificate chain.

## Layout

- `IDEAS.md`: route analysis memo comparing $n_0 = 2$, odd $n_0 = 3$ Ritz, and $n_0 = 4$ routes.
- `README.md`: this summary.
- `src/ThreeLegTFIM.jl`: `RingModel`, exact RP data, symmetry generators, and parameter grid.
- `certify.jl`: generates `results/certificate_g*_n3.json`, `results/partial_g*_L6.json`, and
  `results/summary.json`.
- `check.jl`: verifies all 6 certificates (`--full` replays the $L = 6$ sparse Ritz solves).
- `scripts/scan.jl`: exploratory floating-point scan over $(g, \beta_0)$ at $n_0 = 3$.
- `test/runtests.jl`: unit tests for exact RP, symmetries, $L = 2, 3$ spectra, and $g \to \infty$
  limit.
- `results/`: symlink to `../../../data/models/three_leg_tfim/`, holding the stored certificates,
  partial spectra, and `summary.json`.
