# Two-leg spin-1/2 Heisenberg ladder from twisted traces

This model certifies uniform spectral gaps of the two-leg spin-1/2 Heisenberg ladder at the isotropic
point $J_\perp = 1$ and at $J_\perp = 2$, below the range $J_\perp \ge 17/8$ that the seeds from complete
spectra of [`code/models/heisenberg_ladder`](../heisenberg_ladder/README.md) reach. The seeds come from
temperature lifting of twisted traces, the method of
[`code/models/blbq_lifted_seed`](../blbq_lifted_seed/README.md): complete spectra of the rings of 4, 6, 8
rungs, a few verified low levels per symmetry block on 10 and 12 rungs, and one matrix-product trial state.
A trace bound from reflection positivity covers every level that is not listed.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
| $J_\perp = 1$ | (48, 30) | 0.243783 | even $L \ge 48$ |
| $J_\perp = 1$ | (24, 16) | 0.206677 | even $L \ge 24$ |
| $J_\perp = 2$ | (20, 45/4) | 0.831341 | even $L \ge 20$ |

Lengths count rungs, and every bound holds for periodic ladders with an even number of rungs. For
comparison, the lowest enclosed levels of this model give the gaps 0.51478 of the 12-rung ring at
$J_\perp = 1$ and 1.28197 of the 10-rung ring at $J_\perp = 2$ (floating-point Lanczos vectors; the
enclosures do not prove that no level was missed). $J_\perp = 2$ was an open target of the leaderboard,
which records that seeds of 2 and 4 rungs and the coupled seed of 6 rungs fail there.

## Model

On a periodic ladder of $L$ rungs ($N = 2L$ spins),

```math
H_L = \sum_{j=1}^{L} \sum_{a=1,2} \mathbf{S}_{a,j} \cdot \mathbf{S}_{a,j+1}
      + J_\perp \sum_{j=1}^{L} \mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j}, \qquad \mathbf{S}_{a,L+1} = \mathbf{S}_{a,1},
```

with unit leg coupling. The unit cell is one rung ($d = 4$), and lengths $L$ count rungs. This is the
Hamiltonian of `code/models/heisenberg_ladder` and of the Lean model `CertifiedGaps.HeisenbergLadder`.

## Reflection positivity

With $X = S^x$, $A = iS^y$, $Z = S^z$ (real matrices), rotate the leg-2 spin of every rung by
$u = e^{i\pi S^y}$. The leg bonds are unchanged, the rung term becomes $o = U (J_\perp \mathbf{S}_1 \cdot \mathbf{S}_2) U^{\mathsf T}$
with $U = 1 \otimes u$, and with the internal cell reflection $F = \sigma^y \otimes \sigma^y$

```math
-h = \sum_{C} C \otimes F C F, \qquad
C \in \{X \otimes 1,\ A \otimes 1,\ Z \otimes 1,\ 1 \otimes X,\ 1 \otimes A,\ 1 \otimes Z\}, \qquad F o F = o .
```

`verify_rp` in [`src/LadderLiftedSeed.jl`](src/LadderLiftedSeed.jl) checks these identities over the
rationals, and also that the two-cell term whose spectra are enclosed (physical $S^z$ basis) is the leg
bond plus half of the rung term on either rung. This is the factorization of `code/models/heisenberg_ladder`.

## Seeds and certified bounds

[`METHOD.md`](METHOD.md) proves the sector decomposition of the twisted traces for the ladder and lists
the other steps, which are those of `blbq_lifted_seed`:

1. **Traces.** For the twists $g = 1$, $P = R_z(\pi)$, $C = R_z(2\pi/3)$ of both spins of a rung and even
   $n \le 12$ ($n \le 10$ at $J_\perp = 2$), enclose $`Z(n, g; \beta_0) = e^{-\beta_0 \kappa n}\,\mathrm{Tr}\,e^{-\beta_0 H_n(g)}`$ at one
   $\beta_0$ with a shift $\kappa$ per rung. On the rings with partial spectra the weight of the missed levels is
   bounded at a smaller $\beta'$ from the traces of the shorter rings, and then raised to the power $\beta_0/\beta'$.
2. **Caps.** Polynomial filters bound the shifted transfer eigenvalues in the three symmetry sectors by
   $v_I, v_O, v_N$.
3. **Lift.** Powers of these caps bound the traces at length $k = n_0/2$, which are lifted from $\beta_0$ to
   $\beta$.
4. **Trial state.** A matrix-product state proves $E_0(H_{2n_0}) < -2 n_0 \kappa$.

| $J_\perp$ | $\kappa$ | $\beta_0$ | $\beta'$ (10, 12 rungs) | $v_I$ | $v_O$ | $v_N$ | $k$ | trial state |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $1$ | 1.1560862 | 16 | 4, 5 | 1.00012175 | 0.52333473 | 0.74944103 | 24 | $\chi = 64$, 96 rungs |
| $1$ | 1.1560862 | 16 | 4, 5 | 1.00012175 | 0.52333473 | 0.74944103 | 12 | the same tensor, 48 rungs |
| $2$ | 1.7186916 | 9 | 3 | 1.00911849 | 0.23976350 | 0.49593549 | 10 | $\chi = 32$, 40 rungs |

The results, with the defects rounded up, are:

| $J_\perp$ | $n_0$ | $\beta$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound | rational chain |
|---|---:|---:|---:|---:|---:|---:|
| $1$ | 48 | 30 | 0.000076039230 | 0.000285777274 | 0.243783 | 0.243572 |
| $1$ | 24 | 16 | 0.012147665668 | 0.008827243205 | 0.206677 | 0.206479 |
| $2$ | 20 | 45/4 | 0.000015956368 | 0.000033885501 | 0.831341 | 0.830215 |

The interval bound is `certified_gap_bound`, the rational chain is `rational_gap_chain`. Both hold for every
even $L \ge n_0$. The column $\beta$ is the inverse temperature of the seed (the $\beta_0$ of the headline table); the
$\beta_0$ of the table of caps is the inverse temperature of the traces.

The two seeds at $J_\perp = 1$ use the same levels, the same trial tensor, and the same trace table at
$\beta_0 = 16$ (`SHARED_DATA` in `src/points.jl`). The seed at 24 rungs takes the half length $k = 12$, the
longest ring of the table, and no temperature lift ($\beta = \beta_0$); its bound is smaller, and it holds from
24 rungs on.

## Reproduce

From the repository root, with `OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/check.jl
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/check.jl --full
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/test/runtests.jl
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/certify.jl
```

Measured on a shared two-core aarch64 machine under heavy load, so the processor times are the
meaningful ones:

| command | processor time | wall time |
|---|---:|---:|
| `certify.jl`, three points, from the stored levels | 192 s | 9 min 21 s |
| `check.jl`, three points | 186 s | 10 min 48 s |
| `check.jl --full Jperp_2` | 462 s | 31 min |
| `julia -t 2 check.jl --full Jperp_1` | 1652 s | 1 h 18 min |
| `test/runtests.jl` | 197 s | 17 min 32 s |

Most of the time of `certify.jl` and `check.jl` is the trial energy on 96 rungs, which multiplies
$4096 \times 4096$ matrices and needs 2.7 GB of memory; the full replay at $J_\perp = 1$ needs 3.3 GB.
`check.jl` accepts the names of points. The full replay of `Jperp_1` also covers `Jperp_1_L24`, which has the
same levels and the same trace table. The levels of the rings of 12 rungs (97 blocks of dimension up to
$2.3 \times 10^5$) took about 70 minutes on two threads when they were first computed.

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
  The records `Leaderboard.Records.HeisenbergLadder.Jperp_1_L48`, `Jperp_1_L24`, and `Jperp_2` take the two
  seed defects as hypotheses and prove the gap bounds $0.243781$, $0.206673$, and $0.831336$ for the physical
  ladder Hamiltonian.
- **Proved on paper only:** the sector decomposition of the twisted traces of the ladder (`METHOD.md`,
  Section 1), the trace table, and the tail bound. The Lean library has the sector decomposition for rings
  without an internal reflection; the ladder needs the reflection $F$.
- **Not trusted:** the Lanczos vectors, the trial tensor, and the search for the seed parameters
  (`scripts/`). Their output enters only as data that the checker verifies.

The stored table is widened by $10^{-7}$, so that a replay with another BLAS library falls inside it.

## Layout

| path | content |
|---|---|
| `certify.jl`, `check.jl` | generator and checker |
| `src/LadderLiftedSeed.jl` | pipeline, storage, reflection positivity; `src/points.jl` the parameters |
| `src/TwistedRings.jl` | symmetry blocks of the twisted rings for a cell with $d$ states, enclosed levels |
| `src/TraceTable.jl`, `src/LiftedSeed.jl` | trace bounds, filters, tail bound; the two defects (copies of the files of `blbq_lifted_seed`) |
| `src/TrialEnergy.jl` | upper bound on the energy of the matrix-product state |
| `scripts/trial_state.jl`, `scripts/scan_seed.jl` | floating-point searches for the trial tensor and the seed |
| `test/runtests.jl` | unit tests, a dense comparison of the twisted rings, the partition functions of `code/models/heisenberg_ladder` at $J_\perp = 5/2$, and perturbed certificates |
| `results/certificate_<id>.json` | certificates; `<id>` is `Jperp_1` (seed at 48 rungs), `Jperp_1_L24`, or `Jperp_2` |
| `results/levels_<id>_n*_g*.json.gz` | enclosed levels per ring and twist ($g = 1, 2, 3$ for $1, P, C$); complete for 8 rungs; `Jperp_1_L24` uses the files of `Jperp_1` |
| `results/trial_<id>.json` | trial tensor, integers in units of $2^{-30}$ |
