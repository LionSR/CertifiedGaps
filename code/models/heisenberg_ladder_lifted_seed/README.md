# Two-leg spin-1/2 Heisenberg ladder from twisted traces

This model certifies uniform spectral gaps of the two-leg spin-1/2 Heisenberg ladder at the isotropic
point $J_\perp = 1$ and at $J_\perp = 2$, where the seeds from complete spectra of
[`code/models/heisenberg_ladder`](../heisenberg_ladder/README.md) fail. The seeds come from temperature
lifting of twisted traces, the method of [`code/models/blbq_lifted_seed`](../blbq_lifted_seed/README.md):
complete spectra of the rings of 4, 6, 8 rungs, a few verified low levels on TBD_RINGS rungs, and one
matrix-product trial state. A trace bound from reflection positivity covers every level that is not listed.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
TBD_HEADLINE

Lengths count rungs. The gaps of the rings of 10 rungs are TBD_GAP10 (enclosed levels of this model);
the gap of the infinite isotropic ladder is about $0.50$ in the numerical literature.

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
   $n \le$ TBD_NMAX, enclose $`Z(n, g; \beta_0) = e^{-\beta_0 \kappa n}\,\mathrm{Tr}\,e^{-\beta_0 H_n(g)}`$ at one
   $\beta_0$ with a shift $\kappa$ per rung. On the rings with partial spectra the weight of the missed levels is
   bounded at a smaller $\beta'$ from the traces of the shorter rings, and then raised to the power $\beta_0/\beta'$.
2. **Caps.** Polynomial filters bound the shifted transfer eigenvalues in the three symmetry sectors by
   $v_I, v_O, v_N$.
3. **Lift.** Powers of these caps bound the traces at length $k = n_0/2$, which are lifted from $\beta_0$ to
   $\beta$.
4. **Trial state.** A matrix-product state proves $E_0(H_{2n_0}) < -2 n_0 \kappa$.

TBD_TABLES

The interval bound is `certified_gap_bound`, the rational chain is `rational_gap_chain`. Both hold for every
even $L \ge n_0$. The column $\beta$ is the inverse temperature of the seed, $\beta_0$ in the first table.

## Reproduce

From the repository root, with `OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/check.jl
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/check.jl --full
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/test/runtests.jl
julia --project=code/julia code/models/heisenberg_ladder_lifted_seed/certify.jl
```

TBD_TIMES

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
  TBD_LEAN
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
| `test/runtests.jl` | unit tests, a dense comparison of the twisted rings, and perturbed certificates |
| `results/certificate_<id>.json` | certificates; `<id>` is `Jperp_1` or `Jperp_2` |
| `results/levels_<id>_n*_g*.json.gz` | enclosed levels per ring and twist ($g = 1, 2, 3$ for $1, P, C$); complete for 8 rungs |
| `results/trial_<id>.json` | trial tensor, integers in units of $2^{-30}$ |
