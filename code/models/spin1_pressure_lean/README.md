# Spin-1 Heisenberg chain: the pressure comparison in Lean 4

The finite comparison of partition functions behind the bound $\Delta_L\ge 7/20$ of
[`spin1_all_lengths`](../spin1_all_lengths/README.md) is proved in Lean 4: the capped power-sum
inequalities, the maximum argument on the grid of 81 lengths and 65 inverse temperatures, the
passage to the seed purities and the interpolation to every even length from 40 sites. The
5184 moves of the comparison are checked by the Lean kernel in integer arithmetic. The result
is a Lean theorem that is **conditional** on five statements about the spectra of finite rings,
listed below, which `spin1_all_lengths` certifies by computer and proves on paper. This directory
generates and checks the integer data of that theorem. It gives no new bound.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
| $J=1$, periodic, from the hypotheses below | $(8200,1685)$ | $7/20=0.35$ | even $L\ge40$ |
| the same, from the chain of six doublings | $(8200,1685)$ | $0.350209$ | even $L\ge8200$ |

## Model

```math
H_L=\sum_{j=1}^L \mathbf S_j\cdot\mathbf S_{j+1},\qquad
\mathbf S_{L+1}=\mathbf S_1,\qquad \mathbf S_j^2=2I.
```

One cell is one site and $L$ counts sites. In Lean the levels of $H_L$ are
`CertifiedGaps.SpinOneHeisenberg.spectrum L`, and
$`Z_L(\beta)=\mathrm{Tr}\,e^{-\beta H_L}`$ is `partitionFunction spectrum L β`.

## Reflection positivity

Nothing new is verified here. The Lean proof uses the reflection-positive form
$`-h=\sum_\alpha G_\alpha\otimes\overline{G_\alpha}`$ of the bond term, with $G_\alpha=iS^\alpha$
real antisymmetric and $o=0$, only through the theorem
`CertifiedGaps.SpinOneHeisenberg.hasSpatialMomentBounds`, which is proved in `code/lean/`. The
exact check of the same identity in Julia belongs to `spin1_all_lengths`.

## Seeds and certified bounds

Write $s=1.4014839$, $t_0=29/2$, $N=16402$, and let $n_i$ ($0\le i\le80$, $n_0=40$, $n_{80}=N$)
and $\tau_j$ ($0\le j\le64$, $\tau_0=t_0$, $\tau_{64}=1800$) be the grid of `spin1_all_lengths`.
The data `Leaderboard.Pressure.SpinOne.data` hold decimal rates $x_i$, $y_j$, bounds $A_{ij}$,
trial energies $u_{i\ell}$ and one move with logarithm witnesses for each grid point with $j\ge1$.

**Hypotheses** (`Leaderboard.Pressure.Inputs spectrum data true s`):

1. `energy`: $E_0(N)\le -sN$.
2. `base`: $e^{-s n_i t_0}Z_{n_i}(t_0)\le 1+A_{i0}$ for the 81 lengths.
3. `levels`, first part: at each grid length the lowest level is followed by three levels that
   lie below all others (they may coincide with further levels).
4. `levels`, second part: at the 18 grid lengths from 60 to 224 sites, six further levels, different
   from those four, lie at or below $-s n_i+u_{i\ell}$ for each of the 121 trial energies.
5. `space`: for grid lengths $n_h<n_i$, grid inverse temperatures $\tau_j$ and
   $C\ge Z_N(\tau_j)^{n_h/N}$,
   $`Z_{n_i}\le C^{n_i/n_h}+3\,\bigl((Z_{n_h}-C)_+/3\bigr)^{n_i/n_h}`$.

The interpolation needs in addition `TripletFirst (spectrum L)`, which is statement 3 at every
even $40\le L\le8200$.

**Theorems** (`code/leaderboard/Leaderboard/SpinOnePressure.lean`; axioms `propext`,
`Classical.choice`, `Quot.sound`):

- `seedBounds`: from the hypotheses,
  $`1-P_{\mathrm{s}}(8200,1685)\le10^{-257}`$ and $`1-P_\tau(16400,1685)\le2\cdot10^{-257}`$.
- `gap_of_inputs`: for every even $L\ge8200$ the lowest level is nondegenerate and
  $\Delta_L>\log(1.8975966\cdot10^{256})/1685$, by a chain of six doublings (`chain_valid`,
  checked by the kernel). `gap_gt_of_inputs` is the decimal form $\Delta_L>0.350209$
  (`chain_rate_ge`, also from a kernel check).
- `gap_even_of_inputs`: with `TripletFirst`, $\Delta_L>7/20$ for every even $L\ge40$.

The kernel-checked bounds at the seed are $A(8200,1685)\le2.1202\cdot10^{-258}$ and
$A(16400,1685)\le4.2404\cdot10^{-258}$, where $1+A(n,\beta)$ bounds $e^{-an\beta}Z_n(\beta)$
with $a=-E_0(N)/N$.

Where the hypotheses come from in `spin1_all_lengths`:

| hypothesis | its checker | its [METHOD.md](../spin1_all_lengths/METHOD.md) |
|---|---|---|
| 1 | `verify_trials` (matrix-product trial on 16402 sites) | Section 2 |
| 2 | `base_row` (twisted traces through 16 sites) | Section 2 |
| 3 | none: a proof on paper | Section 6 |
| 4 | `trial_data`, `Momenta` for the energies; the count of levels on paper | Sections 6 and 7 |
| 5 | none: a proof on paper | Sections 3 and 8 |

Both check modes verify that the certificate of `spin1_all_lengths` belongs to its current
sources and input files. `check.jl --full` then recomputes the numbers of 1, 2 and 4 with that
code, including its partial spectra through 16 sites, and tests that the data of the Lean
theorem are at least as large. The shift $s$ is the constant `SHIFT` of that code; the Lean
theorem holds for any real $s$ that satisfies the hypotheses.

Hypothesis 5 with the factor 3 replaced by 1 holds for every reflection-positive ring and is
proved in Lean
(`CertifiedGaps.RPRing.hasSpatialCaps`, `Leaderboard.Pressure.inputs_of_caps`); the finite
comparison with that weaker inequality does not reach $7/20$ ([IDEAS.md](IDEAS.md)).
Hypothesis 5 as stated follows in Lean (`inputs_of_triplets`) from `HasSpatialTriplets`: at
every $\beta>0$ the traces $L\mapsto Z_L(\beta)$ on even $L\ge40$ are limits of power sums
$\sum_i\mu_i^L$ with $\mu_0\ge\mu_1=\mu_2=\mu_3\ge\mu_i\ge0$. This is the spectral content
of Section 8 of `spin1_all_lengths`, a threefold second level of its spatial transfer
operator along the Trotter limit; it is not proved in Lean.

## Reproduce

From the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`, run

```sh
julia --project=code/julia code/models/spin1_pressure_lean/certify.jl
julia --project=code/julia code/models/spin1_pressure_lean/check.jl
julia --project=code/julia code/models/spin1_pressure_lean/check.jl --full
julia --project=code/julia code/models/spin1_pressure_lean/test/runtests.jl
lake build Leaderboard.SpinOnePressure Leaderboard.PressureSpace
```

On a shared aarch64 machine with two cores, Julia 1.12.7 and correctly rounded interval
functions, generation took 196–382 s, the default check 72–102 s, the full check 1019 s (it
recomputes the partial spectra of `spin1_all_lengths` through 16 sites) and the tests 28–36 s.
These times include queueing. With Mathlib and `CertifiedGaps` already built, the Lean build of
the nine modules took about 10 minutes, of which 154 s for the kernel checks of the data module;
peak memory was about 1.1 GB.

`certify.jl` rewrites `code/leaderboard/Leaderboard/PressureSpinOneData.lean`. It must reproduce
the committed file byte for byte; the checker compares the two.

## What is rigorous

- **Proved in Lean 4** (standard axioms only, no `sorry`, no `native_decide`): everything from
  the five hypotheses to the three theorems. This covers Sections 3–5 of the method of
  `spin1_all_lengths` in the periodic even case: the capped power sums with multiplicities
  (`PressureSums.lean`), the maximum argument (`PressureComparison.lean`), the soundness of the
  integer checker (`PressureCheck.lean`), the bridge to `partitionFunction` and the seed
  purities (`PressureBridge.lean`), the interpolation (`PressureInterp.lean`) and the chain.
  The thermal inequality with multiplicity three is proved from hypothesis 3.
- **Checked by the Lean kernel** (`decide +kernel`): the 5184 moves, the grid, the seed, the 69
  interpolation steps, the chain and the enclosures of $\log 10$ and $\log 3$. Exponentials are
  enclosed in integer fixed-point arithmetic with 30 digits.
- **Hypotheses, not proved in Lean**: the five statements above and `TripletFirst`. Statements
  1, 2 and the energies of 4 are computer certificates of `spin1_all_lengths` (interval
  arithmetic and IEEE binary64 with the rounding model stated there); statements 3 and 5 and
  the counting in 4 are proofs on paper in its `METHOD.md`. The link between its Julia
  operators and the Lean `spectrum` is not formal.
- The Julia module `Rules` repeats the Lean checker in `BigInt` arithmetic. It serves the
  generator and gives early failure; the theorem depends only on the kernel checks.
- The search for rates and moves is floating point and comes from `spin1_all_lengths`. It
  only proposes candidates.
- The odd lengths, the lengths below 40, and the rotated closing bond of `spin1_all_lengths`
  (its Sections 9–12) are not treated here.

## Layout

- `certify.jl` and `check.jl` generate and verify `results/certificate.json` and the Lean data
  module `code/leaderboard/Leaderboard/PressureSpinOneData.lean`.
- `src/PressureLean.jl` loads `../spin1_all_lengths/src/SpinOneExcitations.jl` and holds the
  constants. `src/Rules.jl` mirrors `code/leaderboard/Leaderboard/PressureDefs.lean`.
- `src/Design.jl` takes the inputs, builds the table of bounds with its witnesses and the
  chain. `src/LeanData.jl` prints the Lean module. `src/Certificate.jl` stores and checks.
- `test/runtests.jl` tests the integer exponentials against `BigFloat`, the power witnesses,
  the chain, and that modified data are rejected.
- The certificate records the model-local source hashes, the hash of the certificate of
  `spin1_all_lengths` and the hash of the Lean data module.
