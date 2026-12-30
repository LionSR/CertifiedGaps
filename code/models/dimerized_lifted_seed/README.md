# Dimerized spin-1/2 Heisenberg chain from twisted traces

This model certifies uniform spectral gaps of the dimerized spin-1/2 Heisenberg chain at small
dimerization, $\delta = 1/10$ and $\delta = 1/20$, below the range $\delta \ge 1/5$ that the seeds of
[`code/models/dimerized_heisenberg`](../dimerized_heisenberg/README.md) reach. The seeds come from
temperature lifting of twisted traces, the method of
[`code/models/blbq_lifted_seed`](../blbq_lifted_seed/README.md): complete spectra of the rings of 4, 6, 8
cells, a few verified low levels per symmetry block on 10 cells (20 spins), and one matrix-product trial
state. A trace bound from reflection positivity covers every level that is not listed.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
| $\delta = 1/10$ | (20, 99/4) | 0.180296 | even $L \ge 20$ |
| $\delta = 1/20$ | (40, 105/2) | 0.078908 | even $L \ge 40$ |

Lengths count two-spin cells, and every bound holds for periodic chains with an even number of cells
(a number of spins divisible by 4). For comparison, the lowest enclosed levels of this model give the gaps
0.37428 of the 10-cell ring at $\delta = 1/10$ and 0.26972 at $\delta = 1/20$ (floating-point Lanczos vectors; the enclosures do not prove that no level was missed).
`code/models/dimerized_heisenberg` proves that seeds of 2 and 4 cells fail at $\delta = 1/5, 3/20, 1/10$ for
every $\beta_0$, and its coupled seed of 6 cells fails at $\delta = 3/20$.

## Model

On a periodic ring of $L$ cells ($N = 2L$ spins),

```math
H_L = (1 + \delta) \sum_{j=1}^{L} \mathbf{S}_{2j-1} \cdot \mathbf{S}_{2j}
      + (1 - \delta) \sum_{j=1}^{L} \mathbf{S}_{2j} \cdot \mathbf{S}_{2j+1}, \qquad \mathbf{S}_{2L+1} = \mathbf{S}_{1},
```

with $0 \le \delta < 1$. The unit cell is one strong bond ($d = 4$), and lengths $L$ count cells. This is the
Hamiltonian of `code/models/dimerized_heisenberg` and of the Lean model
`CertifiedGaps.DimerizedHeisenberg`.

## Reflection positivity

With $X = S^x$, $A = iS^y$, $Z = S^z$ (real matrices), rotate the right spin of every cell by
$e^{i\pi S^y} = 2A$. The cell term becomes $o = U ((1 + \delta)\, \mathbf{S}_a \cdot \mathbf{S}_b) U^{\mathsf T}$ with
$U = 1 \otimes 2A$, and with the internal cell reflection $F$ (the swap of the two spins of a cell) the
weak bond $h$ between neighboring cells satisfies

```math
-h = (1 - \delta) \sum_{C} C \otimes F C F, \qquad
C \in \{1 \otimes X,\ 1 \otimes A,\ 1 \otimes Z\}, \qquad F o F = o .
```

`verify_rp` in [`src/DimerizedLiftedSeed.jl`](src/DimerizedLiftedSeed.jl) checks these identities over
the rationals, and also that the two-cell term whose spectra are enclosed (physical $S^z$ basis) is the
weak bond plus half of the cell term on either cell. This is the factorization of
`code/models/dimerized_heisenberg`.

## Seeds and certified bounds

[`METHOD.md`](METHOD.md) proves the sector decomposition of the twisted traces for this chain and lists
the other steps, which are those of `blbq_lifted_seed`:

1. **Traces.** For the twists $g = 1$, $P = R_z(\pi)$, $C = R_z(2\pi/3)$ of both spins of a cell and the even
   lengths $n$ of the table, enclose $`Z(n, g; \beta_0) = e^{-\beta_0 \kappa n}\,\mathrm{Tr}\,e^{-\beta_0 H_n(g)}`$ at one
   $\beta_0$ with a shift $\kappa$ per cell. On the rings with partial spectra the weight of the missed levels is
   bounded at a smaller $\beta'$ from the traces of the shorter rings, and then raised to the power $\beta_0/\beta'$.
2. **Caps.** Polynomial filters bound the shifted transfer eigenvalues in the three symmetry sectors by
   $v_I, v_O, v_N$.
3. **Lift.** Powers of these caps bound the traces at length $k = n_0/2$, which are lifted from $\beta_0$ to
   $\beta$.
4. **Trial state.** A matrix-product state proves $E_0(H_{2n_0}) < -2 n_0 \kappa$.

| $\delta$ | $\kappa$ | $\beta_0$ | $\beta'$ | longest ring | $v_I$ | $v_O$ | $v_N$ | $k$ | trial state |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $1/10$ | 0.9144905 | 22 | 4 | 10 cells | 1.00013978 | 0.35461001 | 0.64694493 | 10 | $\chi = 32$, 40 cells |
| $1/20$ | 0.8967517 | 28 | 4 | 10 cells | 1.00055748 | 0.50800018 | 0.78128976 | 20 | $\chi = 32$, 80 cells |

The results, with the defects rounded up, are:

| $\delta$ | $n_0$ | $\beta$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound | rational chain |
|---|---:|---:|---:|---:|---:|---:|
| $1/10$ | 20 | 99/4 | 0.002277825748 | 0.004350526265 | 0.180296 | 0.180168 |
| $1/20$ | 40 | 105/2 | 0.002951327063 | 0.006088479291 | 0.078908 | 0.078847 |

The interval bound is `certified_gap_bound`, the rational chain is `rational_gap_chain`. Both hold for every
even $L \ge n_0$. The column $\beta$ is the inverse temperature of the seed (the $\beta_0$ of the headline table); the
$\beta_0$ of the table of caps is the inverse temperature of the traces.

## Reproduce

From the repository root, with `OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/dimerized_lifted_seed/check.jl
julia --project=code/julia code/models/dimerized_lifted_seed/check.jl --full
julia --project=code/julia code/models/dimerized_lifted_seed/test/runtests.jl
julia --project=code/julia code/models/dimerized_lifted_seed/certify.jl
```

Measured on a shared two-core aarch64 machine under heavy load, so the processor times are the
meaningful ones:

| command | processor time | wall time |
|---|---:|---:|
| `check.jl` (both points) | 39 s | 2 min 18 s |
| `check.jl --full delta_1_10` | 494 s | 32 min 24 s |
| `check.jl --full delta_1_20` | 520 s | 31 min 46 s |
| `test/runtests.jl` | 272 s | 16 min 29 s |
| `certify.jl` (both points, stored levels and trial tensors) | 41 s | 2 min 49 s |

`check.jl` accepts the names of points. The trial tensors come from `scripts/trial_state.jl` and the seed
parameters from `scripts/scan_seed.jl`; both are floating-point searches whose output the checker verifies.

## What is rigorous

- **Exact:** the reflection-positivity identities, the filters and their caps, every condition of the Lean
  predicate `LiftedSeed.Valid` (`check_seed`), and the rational doubling chain.
- **Interval arithmetic:** the Boltzmann weights, the powers of the tail bounds, and `certified_gap_bound`.
- **IEEE binary64 with a priori rounding bounds:** the spectra (`verified_eigen` of the core for complete
  blocks, `enclose_levels` for the Lanczos levels) and the trial energy. This uses the model of
  `CertifiedGaps.VerifiedSpectra`: round to nearest, gradual underflow, and the bound $\gamma_n$ for sums and dot
  products in any order.
- **Proved in Lean 4:** the implication from the trace table and the trial state to the two purities
  (`CertifiedGaps.LiftedSeed.purities`, for any traces with the three sectors) and the doubling argument.
  The records `Leaderboard.Records.DimerizedHeisenberg.delta_1_10` and `delta_1_20` take the two seed defects
  as hypotheses and prove the gap bounds $0.180293$ and $0.078907$ for the physical chain Hamiltonian.
- **Proved on paper only:** the sector decomposition of the twisted traces of the dimerized chain
  (`METHOD.md`, Section 1), the trace table, and the tail bound (`METHOD.md` of `blbq_lifted_seed`). The Lean
  library has the sector decomposition for rings without an internal reflection; this chain needs the
  reflection $F$.
- **Not trusted:** the Lanczos vectors, the trial tensor, and the search for the seed parameters
  (`scripts/`). Their output enters only as data that the checker verifies.

The stored table is widened by $10^{-7}$, so that a replay with another BLAS library falls inside it.

## Layout

| path | content |
|---|---|
| `certify.jl`, `check.jl` | generator and checker |
| `src/DimerizedLiftedSeed.jl` | pipeline, storage, reflection positivity; `src/points.jl` the parameters |
| `src/TwistedRings.jl` | symmetry blocks of the twisted rings for a cell with $d$ states, enclosed levels |
| `src/TraceTable.jl`, `src/LiftedSeed.jl` | trace bounds, filters, tail bound; the two defects (copies of the files of `blbq_lifted_seed`) |
| `src/TrialEnergy.jl` | upper bound on the energy of the matrix-product state |
| `scripts/trial_state.jl`, `scripts/scan_seed.jl` | floating-point searches for the trial tensor and the seed |
| `test/runtests.jl` | unit tests, a dense comparison of the twisted rings, the partition functions of `code/models/dimerized_heisenberg` at $\delta = 1/2$, and perturbed certificates |
| `results/certificate_<id>.json` | certificates; `<id>` is `delta_1_10` or `delta_1_20` |
| `results/levels_<id>_n*_g*.json.gz` | enclosed levels per ring and twist ($g = 1, 2, 3$ for $1, P, C$); complete for 8 cells |
| `results/trial_<id>.json` | trial tensor, integers in units of $2^{-30}$ |
