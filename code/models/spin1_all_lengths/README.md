# Spin-1 Heisenberg chain with momentum trials

The periodic spin-1 Heisenberg chain has a unique ground state and a computer-certified
gap of at least $0.35$ at **every length from two sites onward**. This improves the
[all-even bound](../blbq_all_even/README.md) of $0.150148$.
The same conclusion holds for all lengths from 328 onward with an arbitrary
spin rotation on the closing bond.

| parameter | seed (n₀, β₀) | certified gap ≥ | lengths covered |
|---|---|---:|---|
| $J=1$, periodic | $(8200,1685)$ | $7/20=0.35$ | all $L\ge2$ |
| $J=1$, any rotation | same periodic seed | $7/20=0.35$ | all $L\ge328$ |

## Model

```math
H_L=\sum_{j=1}^L \mathbf S_j\cdot\mathbf S_{j+1},\qquad
\mathbf S_{L+1}=\mathbf S_1,\qquad \mathbf S_j^2=2I.
```

One cell is one site. At $L=2$ both terms count. In the rotated case take
$\mathbf S_{L+1}=R\mathbf S_1$ with $R\in\mathrm{SO}(3)$.
For comparison, the quantum
Monte Carlo estimate is about $0.41048$
([Todo and Kato](https://arxiv.org/abs/cond-mat/9911047)).

## Reflection positivity

In the Cartesian basis $G_\alpha=iS^\alpha$ is real antisymmetric and $o=0$.
The checker calls `BLBQLiftedSeed.verify_rp` at $\theta=0$ to verify
$`-h=\sum_\alpha G_\alpha\otimes\overline{G_\alpha}`$ and the change to the
magnetic basis by exact arithmetic. The rotation enters the trace as a
unitary insertion. Reflection positivity is required only of the bulk model.

## Seeds and certified bounds

The certified defects are

```math
1-P_{\mathrm{s}}(8200,1685)\le 1/10^{257},\qquad
1-P_\tau(16400,1685)\le 2/10^{257}.
```

The [proof](METHOD.md) compares partition functions at finitely many lengths
and inverse temperatures. It uses twisted traces through 16 sites at $29/2$,
a variational energy on 16402 sites and momentum trials on selected rings of
60 to 224 sites. A maximum argument checks upper bounds on the pressure
in the two directions simultaneously. Triplet counting applies in both directions
by a strand construction for the spatial transfer matrix (Section 8).

- For even $L\ge8200$ the two-purity doubling criterion gives $0.35$ via both
  the interval recurrence and a two-step rational chain with a uniform tail.
- Interpolation on the same grid covers even $40\le L<8200$.
- Trial energies and trace bounds at inverse temperature 11 cover even
  $10\le L\le38$. Complete verified spectra cover $L=2,4,6,8$.
- Complete spectra cover odd $3\le L\le9$. Signed spatial moments and
  variational bounds at inverse temperature 10 cover odd $11\le L\le95$.
- A second grid temperature bounds the leading thermal weight. Together
  with momentum trials this covers odd $97\le L\le327$.
- From 328 sites onward the estimates work for every rotation, by signed
  interpolation up to 8200 and the even periodic recurrence thereafter.
  Sections 9–12 give the proof without assuming any degeneracy at the gap.

## Reproduce

From the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`, run

```sh
julia --project=code/julia code/models/spin1_all_lengths/certify.jl
julia --project=code/julia code/models/spin1_all_lengths/check.jl
julia --project=code/julia code/models/spin1_all_lengths/check.jl --full
julia --project=code/julia code/models/spin1_all_lengths/test/runtests.jl
```

On a shared aarch64 machine with Julia 1.12.7 and correctly rounded interval
functions, generation took 180 s, the default check 177 s, full spectral
replay 656 s and the tests 59 s. These times include queueing.
Generating the 16-site levels separately took 277 s and the odd levels
70 s. The optional variational search took 71 s.

## What is rigorous

- Both check modes verify the reflection-positive identity, the sector filters,
  the omitted spectral weight, both kinds of trial energies and the short rings.
  The default trusts the hash-pinned level enclosures for 10–14 and 16 sites.
  `--full` recomputes them and checks that the new enclosures suffice.
- Spectral enclosures and matrix-product contractions assume IEEE binary64 with
  round-to-nearest, gradual underflow and the standard $`\gamma_n`$ dot-product
  bound for arbitrary summation order and FMA. See the [underlying
  method](../blbq_lifted_seed/METHOD.md) and [Sections 2 and 7](METHOD.md).
- Grid comparisons use `IntervalArithmetic` with `BigFloat` endpoints. The
  floating-point searches for tensors, filters, rates and predecessors supply
  candidates. The checker verifies the required inequalities independently.
  Interval functions must be correctly rounded. See
  [issue #196](https://github.com/LionSR/CertifiedGaps/issues/196) for a platform caveat.
- This is a computer certificate. The finite comparison, trial bounds and
  triplet argument in [METHOD.md](METHOD.md) are mathematical proofs outside Lean.

## Layout

- `certify.jl` and `check.jl` generate and verify `results/certificate.json`.
- `src/SpinOneExcitations.jl` checks the inputs, seed, short rings and gap.
  `src/Comparison.jl` searches for and verifies the pressure bounds.
- `src/Sixteen.jl` adds partial spectra to those of [the earlier
  certificate](../blbq_lifted_seed/README.md). `scripts/levels.jl` generates
  `results/levels.json`. A full replay leaves this file untouched.
- `src/OddMoments.jl` handles signed powers. `scripts/odd.jl` supplies
  `results/odd.json` for lengths 11 and 13. `src/Interpolation.jl` checks
  the interpolation and the tail for arbitrary rotations.
- `src/Momenta.jl` checks `results/magnon.json`. The optional floating-point
  search `scripts/magnon.jl` takes a new output path. Eigenvector choices and
  roundoff can affect its output.
- `test/` checks small cases and deliberately invalid inputs. `IDEAS.md` and
  `METHOD.md` give the route analysis and proof.
- The certificate records model-local source hashes and hashes of the levels
  and tensors used here, including those from `data/models/blbq_lifted_seed/`.
