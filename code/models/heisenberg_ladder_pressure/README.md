# Two-leg spin-1/2 Heisenberg ladder by pressure comparison

This model certifies uniform spectral gaps of the two-leg spin-1/2 Heisenberg ladder at the
isotropic point $J_\perp = 1$ and at $J_\perp = 2$ on **every even ring of at least four rungs**. It
applies the finite pressure comparison of
[`code/models/spin1_all_lengths`](../spin1_all_lengths/README.md) to the stored levels and trial
tensors of [`code/models/heisenberg_ladder_lifted_seed`](../heisenberg_ladder_lifted_seed/README.md),
with momentum trials at $J_\perp = 1$. No new spectrum is computed.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
| $J_\perp = 1$ | (8200, 1500) | @G1@ | even $L \ge 4$ |
| $J_\perp = 2$ | (8200, 600) | 1.015 | even $L \ge 4$ |

Lengths count rungs. The previous bounds were $0.243783$ for even $L \ge 48$ and $0.206677$ for even
$L \ge 24$ at $J_\perp = 1$, and $0.831341$ for even $L \ge 20$ at $J_\perp = 2$. For comparison, the lowest
enclosed levels of the lifted-seed model give the gaps $0.51478$ of the 12-rung ring at
$J_\perp = 1$ and $1.28197$ of the 10-rung ring at $J_\perp = 2$ (floating-point Lanczos vectors; the
enclosures do not prove that no level was missed).

## Model

On a periodic ladder of $L$ rungs ($N = 2L$ spins),

```math
H_L = \sum_{j=1}^{L} \sum_{a=1,2} \mathbf{S}_{a,j} \cdot \mathbf{S}_{a,j+1}
      + J_\perp \sum_{j=1}^{L} \mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j}, \qquad \mathbf{S}_{a,L+1} = \mathbf{S}_{a,1},
```

with unit leg coupling. The unit cell is one rung ($d = 4$), and lengths $L$ count rungs. This is the
Hamiltonian of `code/models/heisenberg_ladder` and `code/models/heisenberg_ladder_lifted_seed`.

## Reflection positivity

The factorization is that of the two ladder models: with $X = S^x$, $A = iS^y$, $Z = S^z$, the leg-2
spin of every rung rotated by $e^{i\pi S^y}$, and the internal cell reflection
$F = \sigma^y \otimes \sigma^y$,

```math
-h = \sum_{C} C \otimes F C F, \qquad
C \in \{X \otimes 1,\ A \otimes 1,\ Z \otimes 1,\ 1 \otimes X,\ 1 \otimes A,\ 1 \otimes Z\}, \qquad F o F = o .
```

The checker calls `verify_rp` of `heisenberg_ladder_lifted_seed`, which checks these identities
over the rationals. Reflection positivity is used twice: for the doubling chain from the seed, and
for the statement that the traces are power sums in the ring length ([`METHOD.md`](METHOD.md),
Section 1).

## Seeds and certified bounds

[`METHOD.md`](METHOD.md) gives the proof. In outline:

1. **Initial bounds.** At one inverse temperature $t_0$ the stored levels give upper bounds on the
   shifted traces of the rings of at most 12 rungs (10 at $J_\perp = 2$), and the sector caps extend
   them to every longer even ring.
2. **End ring.** The trial state on $N = 16402$ rungs proves $E_N < -Ns$.
3. **Comparison.** On a grid of about 90 even lengths up to $N$ and of inverse temperatures from $t_0$, two
   lists of rates bound the finite-size energy defect $D(n) = -E_n/n + E_N/N$ and the excited
   pressure $P(t)$. Every grid entry gets an upper bound on the normalized trace from one earlier
   entry by a capped power-sum inequality, with multiplicity three in time (the triplet at the gap)
   and one in space. A maximum argument shows that the strict comparisons of both lists imply the
   bounds.
4. **Momentum trials** ($J_\perp = 1$). On the 30 grid lengths from 42 to 390 rungs, matrix-product
   states with one insertion at the momenta $\pi + 2\pi l/n$, $1 \le l \le \lceil n/10 \rceil$, give
   lower bounds on the weights of six eigenstates each, which are subtracted from the excited
   mass in the first time step.
5. **All lengths.** The grid entries at $(n_0, \beta_0)$ and $(2n_0, \beta_0)$ bound the two seed
   defects, and the doubling chain covers even $L \ge n_0$. Between adjacent grid lengths the
   spatial monotonicity of the traces and the triplet give the gap; below the grid the complete
   spectra (4, 6, 8 rungs) and trace bounds with an upper bound on the ground energy do.

| $J_\perp$ | shift $s$ | $t_0$ | grid lengths | momentum trials | $n_0$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound | rational chain |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| $1$ | 1.15608621 | 12 | 24 to 16402 | 42 to 390 rungs | 8200 | 1500 | @ES1@ | @ET1@ | @IB1@ | @RC1@ |
| $2$ | 1.7186916 | 9 | 20 to 16402 | none | 8200 | 600 | $3.5 \times 10^{-266}$ | $7 \times 10^{-266}$ | 1.015978 | 1.015738 |

The certified bound is the rounded value of the headline table ($@G1@$ and $1.015$); the interval
bound and the rational chain of the seed are slightly larger. The seed $(n_0, \beta_0)$ only closes
the argument for $L \ge n_0$; the bound for $4 \le L < n_0$ comes from the grid.

Without the momentum trials the same method gives $0.355$ at $J_\perp = 1$ (seed $(8200, 1685)$,
$t_0 = 29/2$), which was certified during development.

## Reproduce

From the repository root, with `OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/heisenberg_ladder_pressure/check.jl
julia --project=code/julia code/models/heisenberg_ladder_pressure/check.jl --full
julia --project=code/julia code/models/heisenberg_ladder_pressure/test/runtests.jl
julia --project=code/julia code/models/heisenberg_ladder_pressure/certify.jl
```

Measured on a shared two-core aarch64 machine under load:

| command | processor time | wall time | peak memory |
|---|---:|---:|---:|
@TIMES@

`check.jl` accepts the names of points. The full replay recomputes the levels of the rings of 8,
10 and 12 rungs of `heisenberg_ladder_lifted_seed` (the same computation as its own `--full`).
The long power of the $4096 \times 4096$ trial transfer matrix dominates the default check at
$J_\perp = 1$.

## What is rigorous

- **Exact:** the reflection-positivity identities, the filters and their caps, the grid, the
  stored rates, the seed defects, and the rational doubling chain.
- **Interval arithmetic:** the initial trace bounds, every step of the comparison and its strict
  comparisons, the interpolation between grid lengths, the tests of the short rings, the
  momentum-trial energies and weights, and `certified_gap_bound`.
- **IEEE binary64 with a priori rounding bounds:** the spectra (`verified_eigen` of the core for
  complete blocks, `enclose_levels` for the Lanczos levels), the trial energy on the end ring and
  on the short rings, and the products of transfer-matrix blocks of the momentum trials. This is
  the model of `CertifiedGaps.VerifiedSpectra`: round to nearest, gradual underflow, and the bound
  $\gamma_n$ for sums and dot products in any order.
- **Proved on paper only:** the pressure comparison (`METHOD.md`, Sections 1 to 5 and 7), the
  sector decomposition of the twisted traces (the lifted-seed method), and the statement that the
  first excited level of every even ladder ring is a triplet with momentum $\pi$ (`METHOD.md`,
  Section 6, from Theorem 1 of the general-spin working note). No Lean record is added: the Lean
  companions of the previous bounds remain those of `heisenberg_ladder_lifted_seed`.
- **Not trusted:** the Lanczos vectors, the trial tensors, the rates and the predecessors of the
  grid, and the scripts under `scripts/`. They enter only as data that the checker verifies.

The elementary functions of the interval arithmetic must be correctly rounded. On aarch64 the
stock `CRlibm` build is known to violate this (repository issue 196).

## Layout

| path | content |
|---|---|
| `certify.jl`, `check.jl` | generator and checker |
| `src/LadderPressure.jl` | pipeline: trace bounds, trial states, short rings, storage; `src/points.jl` the parameters |
| `src/Comparison.jl` | the grid, the search for the rates, and the interval verification of the comparison |
| `src/Momenta.jl` | momentum trials: contractions of the two tensors on finite rings |
| `scripts/scan.jl` | floating-point scan of the base inverse temperature and of the short rings |
| `scripts/magnon.jl` | floating-point search for the tensors of the momentum trials |
| `test/runtests.jl` | unit tests of the inequalities, the comparison on an exactly solvable family, the momentum trials against dense diagonalization, and the stored certificates |
| `results/certificate_<id>.json` | certificates; `<id>` is `Jperp_1` or `Jperp_2` |
| `results/magnon_Jperp_1.json` | the two tensors of the momentum trials, integers in units of $2^{-30}$ |

The levels and the trial tensors are read from `data/models/heisenberg_ladder_lifted_seed` and
pinned by their SHA-256 hashes in the certificates.
