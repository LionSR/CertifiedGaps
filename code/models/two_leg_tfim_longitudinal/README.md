# Two-leg Ising ladder in transverse and longitudinal fields

Certified uniform spectral gaps for the periodic two-leg Ising ladder in both transverse ($g$)
and longitudinal ($h$) fields across the ferromagnetic confined phase ($g = 1/2, 1, 3/2 < g_c
\approx 1.832$), the critical neighborhood ($g = 2$), and the paramagnetic phase ($g = 3$), using
coupled half-length $n_0 = 4$ rung seeds ($L = 4$ complete verified spectra plus $L = 8$ sparse
Rayleigh–Ritz lower bounds). At each point, Lean 4 proves the gap bound in the physical $Z$ basis from the seed inequalities,
covering every even ring of $L \ge 4$ rungs ($N = 2L \ge 8$ spins).

| $(g, h)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/2, 1)$ | $(4, 19/8)$ | $6.067450$ | even $L \ge 4$ rungs |
| $(1/2, 1/2)$ | $(4, 5/2)$ | $5.111615$ | even $L \ge 4$ rungs |
| $(1/2, 1/4)$ | $(4, 27/8)$ | $3.201658$ | even $L \ge 4$ rungs |
| $(1/2, 1/8)$ | $(4, 4)$ | $1.385291$ | even $L \ge 4$ rungs |
| $(1, 1)$ | $(4, 15/8)$ | $5.336868$ | even $L \ge 4$ rungs |
| $(1, 1/2)$ | $(4, 15/8)$ | $4.201501$ | even $L \ge 4$ rungs |
| $(1, 1/4)$ | $(4, 19/8)$ | $2.614069$ | even $L \ge 4$ rungs |
| $(1, 1/8)$ | $(4, 4)$ | $1.217118$ | even $L \ge 4$ rungs |
| $(3/2, 1)$ | $(4, 3/2)$ | $4.630780$ | even $L \ge 4$ rungs |
| $(3/2, 1/2)$ | $(4, 13/8)$ | $3.202489$ | even $L \ge 4$ rungs |
| $(3/2, 1/4)$ | $(4, 2)$ | $1.737890$ | even $L \ge 4$ rungs |
| $(3/2, 1/8)$ | $(4, 25/8)$ | $0.633132$ | even $L \ge 4$ rungs |
| $(2, 1)$ | $(4, 11/8)$ | $3.941198$ | even $L \ge 4$ rungs |
| $(2, 1/2)$ | $(4, 3/2)$ | $2.204085$ | even $L \ge 4$ rungs |
| $(2, 1/4)$ | $(4, 15/8)$ | $0.733901$ | even $L \ge 4$ rungs |
| $(3, 1)$ | $(4, 9/8)$ | $3.006101$ | even $L \ge 4$ rungs |
| $(3, 1/2)$ | $(4, 5/4)$ | $1.271068$ | even $L \ge 4$ rungs |
| $(3, 1/4)$ | $(4, 3/2)$ | $0.167206$ | even $L \ge 4$ rungs |

## Model

The Hamiltonian on a periodic ring of $L$ two-spin rungs ($N = 2L$ spin-½ sites, cell dimension
$d = 4$) is

```math
H_L = -\sum_{j=1}^L \big(Z_{j,1} Z_{j+1,1} + Z_{j,2} Z_{j+1,2} + Z_{j,1} Z_{j,2}\big)
  - g \sum_{j=1}^L (X_{j,1} + X_{j,2})
  - h \sum_{j=1}^L (Z_{j,1} + Z_{j,2}),
\qquad g \ge 0,\quad h > 0,
```

with Pauli operators $X, Z$ and periodic boundary conditions $L + 1 \equiv 1$. Ring lengths $L$
and the seed length $n_0$ count two-spin rungs ($N = 2L$ spins).

## Reflection positivity

In the physical $Z$ basis (no basis change, trivial internal cell reflection $F = I_4$),

```math
-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2,
\qquad o = -Z_1 Z_2 - g(X_1 + X_2) - h(Z_1 + Z_2),
```

where $Z_1 = Z \otimes I_2$ and $Z_2 = I_2 \otimes Z$ are exact real symmetric integer matrices
and $o$ is real symmetric. This factorization is verified in exact rational arithmetic by
`TwoLegTFIMLongitudinal.ladder_rp` and formalized directly in Lean 4 as
`Leaderboard.Models.TwoLegIsingLongitudinal.model`.

## Seeds and certified bounds

Each certificate combines the complete verified spectrum of the $4$-rung ring ($4^4 = 256$
states) with verified sparse Rayleigh–Ritz lower bounds on $Z_8(\beta_0)$ and $Z_8(2\beta_0)$
($4^8 = 65,536$ states, decomposed by translation, leg exchange, and lattice reflection; 24 Ritz
levels in the $(k = 0, +1)$ ground-state block and 12 in all other blocks), with a $10^{-8}$
defect pad. All bounds below are rounded down.

| $g$ | $h$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Chain $\Delta_L >$ | Lean $\Delta_L >$ | $\Delta_8$ (Ritz) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/2$ | $1$ | $19/8$ | $3.2256231 \times 10^{-8}$ | $2.4829498 \times 10^{-7}$ | $6.067450$ | $6.062119$ | $6.067427$ | $7.8789$ |
| $1/2$ | $1/2$ | $5/2$ | $1.5577568 \times 10^{-7}$ | $1.2715046 \times 10^{-6}$ | $5.111615$ | $5.106550$ | $5.111592$ | $6.7949$ |
| $1/2$ | $1/4$ | $27/8$ | $3.9033035 \times 10^{-6}$ | $7.8107551 \times 10^{-6}$ | $3.201658$ | $3.197903$ | $3.201641$ | $6.2228$ |
| $1/2$ | $1/8$ | $4$ | $0.0007528706$ | $0.0015054477$ | $1.385291$ | $1.383708$ | $1.385277$ | $3.9428$ |
| $1$ | $1$ | $15/8$ | $3.6742247 \times 10^{-6}$ | $1.9945953 \times 10^{-5}$ | $5.336868$ | $5.330112$ | $5.336838$ | $7.5546$ |
| $1$ | $1/2$ | $15/8$ | $2.7260682 \times 10^{-5}$ | $0.0001688743$ | $4.201501$ | $4.198122$ | $4.201471$ | $6.2533$ |
| $1$ | $1/4$ | $19/8$ | $0.0003788351$ | $0.0007789794$ | $2.614069$ | $2.611401$ | $2.614045$ | $5.4811$ |
| $1$ | $1/8$ | $4$ | $0.0014714922$ | $0.0029414303$ | $1.217118$ | $1.215534$ | $1.217104$ | $3.7496$ |
| $3/2$ | $1$ | $3/2$ | $6.4221659 \times 10^{-5}$ | $0.0004301824$ | $4.630780$ | $4.626556$ | $4.630742$ | $7.1106$ |
| $3/2$ | $1/2$ | $13/8$ | $0.0006077159$ | $0.0023546046$ | $3.202489$ | $3.198590$ | $3.202454$ | $5.5002$ |
| $3/2$ | $1/4$ | $2$ | $0.0055117595$ | $0.0118405457$ | $1.737890$ | $1.736307$ | $1.737862$ | $4.3862$ |
| $3/2$ | $1/8$ | $25/8$ | $0.0241172442$ | $0.0477632527$ | $0.633132$ | $0.632625$ | $0.633114$ | $3.2563$ |
| $2$ | $1$ | $11/8$ | $0.0004598214$ | $0.0019136702$ | $3.941198$ | $3.936590$ | $3.941157$ | $6.6472$ |
| $2$ | $1/2$ | $3/2$ | $0.0050089005$ | $0.0148332550$ | $2.204085$ | $2.201973$ | $2.204048$ | $4.7218$ |
| $2$ | $1/4$ | $15/8$ | $0.0376798802$ | $0.0811839053$ | $0.733901$ | $0.733056$ | $0.733871$ | $3.2702$ |
| $3$ | $1$ | $9/8$ | $0.0038410226$ | $0.0141722470$ | $3.006101$ | $3.003286$ | $3.006052$ | $6.1257$ |
| $3$ | $1/2$ | $5/4$ | $0.0256111060$ | $0.0716919837$ | $1.271068$ | $1.269801$ | $1.271024$ | $4.1967$ |
| $3$ | $1/4$ | $3/2$ | $0.0716110416$ | $0.1604031902$ | $0.167206$ | $0.167074$ | $0.167169$ | $3.1900$ |

Lean 4 records live in `Leaderboard.Records.TwoLegIsingLongitudinal` (`g_1_2_h_1` through
`g_3_h_1_4`).

## Reproduce

Run from the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`:

```sh
# Regenerate all 18 certificates and L = 8 partial Ritz spectra (~1 min 49 s, ~1.5 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_tfim_longitudinal/certify.jl

# Fast verification of exact RP, L = 4 spectra, stored L = 8 Ritz hashes, seeds, and bounds (~36 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_tfim_longitudinal/check.jl

# Full replay including fresh L = 8 sparse Rayleigh-Ritz solves (~1 min 21 s, ~1.4 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_tfim_longitudinal/check.jl --full

# Unit and regression tests (24/24 pass, ~25 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/two_leg_tfim_longitudinal/test/runtests.jl
```

## What is rigorous

- **Exact algebra:** the reflection-positivity identity
  $-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2$ and real symmetry of $o$ are verified
  in exact rational arithmetic (`ladder_rp`) and formalized in Lean 4.
- **Spectral enclosures:** $L = 4$ complete spectra use `CertifiedGaps.VerifiedSpectra` (exact
  block assembly, IEEE binary64 + BLAS residual/orthogonality verification with a priori
  $\gamma_n$ rounding bounds, Weyl/polar-factor enclosures, and interval $\log Z$ summation).
  $L = 8$ partition-function lower bounds use `CertifiedGaps.RitzBounds` (verified Rayleigh–Ritz
  eigenvalue upper bounds across every symmetry block, combined via the exact coupling identity).
- **Doubling recurrence and Lean 4 proofs:** the rational chain and interval bounds use
  `CertifiedGaps.Recurrence` and `IntervalArithmetic`;
  `Leaderboard.Models.TwoLegIsingLongitudinal`, `Leaderboard.Chains.TwoLegIsingLongitudinal`,
  and `Leaderboard.Records.TwoLegIsingLongitudinal` prove every seeded theorem directly in the
  physical $Z$ basis using only standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostics:** `scripts/scan.jl` is a diagnostic script not used in the
  certificate chain.

## Layout

- `IDEAS.md`: route analysis memo and outcome summary.
- `README.md`: this summary.
- `src/TwoLegTFIMLongitudinal.jl`: `RingModel`, exact RP data, and 18-point driver.
- `certify.jl`: generates `results/certificate_g*_h*_n4.json`, `results/partial_g*_h*_L8.json`,
  and `results/summary.json`.
- `check.jl`: verifies all 18 certificates (`--full` replays fresh $L = 8$ sparse Ritz solves).
- `scripts/scan.jl`: diagnostic scan script.
- `test/runtests.jl`: unit tests for exact RP, classical ferromagnetic limit, paramagnetic limit,
  symmetry blocking, and verified $L = 4$ dimensions.
- `results/`: symlink to `../../../data/models/two_leg_tfim_longitudinal/`, holding all 18
  certificates, partial spectra, and `summary.json`.
