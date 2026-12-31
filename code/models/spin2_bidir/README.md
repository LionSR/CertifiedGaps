# Spin-2 Heisenberg chain with auxiliary spatial trials

**No certificate.** This pilot studies the spatial steps of the
[projected trace](../spin2/METHOD.md#paper-v-projected-trace) on even rings.
It constructs trial functions from the dimension-295 tensor in this repository
and uses the spin-2 angular code without requiring the Paper V trial archive.
The thermal steps and the initial projected trace remain assumptions.

## Model

The unit cell is a single spin two. The physical length $L$ counts sites.
Use unit exchange, periodic boundary conditions and zero on-site field,

```math
H_L=\sum_{j=1}^L \mathbf S_j\cdot\mathbf S_{j+1},\qquad
\mathbf S_{L+1}=\mathbf S_1.
```

## Reflection positivity

Represent a spin two on the real symmetric traceless $3\times3$ matrices.
If $(J_a)_{bc}=\epsilon_{abc}$, the operators $G_a Q=J_a Q-QJ_a$ are
real antisymmetric in a Frobenius-orthonormal basis. With $G_a=i S^a$,

```math
-h=\sum_{a=x,y,z}G_a\otimes\overline{G_a}.
```

[Reflection.jl](src/Reflection.jl) checks the identity, the spin commutators
and the Casimir in an orthogonal rational basis with its exact Gram matrix.

## Result

The [conditional Lean theorem](../spin2/README.md#result) for even $L\ge512$
gives a gap above $1/100$ under numerical and spectral hypotheses. This study
addresses only spatial inputs. Each length step assumes a ceiling on the
incoming projected trace at the stated inverse temperature. Neither a projected
trace estimate at the start of the chain nor the ordinary seed purities of
the spacetime bootstrap follow from the auxiliary spectra alone.

## Reproduce

From the repository root with Julia 1.12 and one BLAS thread, run

```sh
export OPENBLAS_NUM_THREADS=1
julia --project=code/julia code/models/spin2_bidir/check.jl
julia --project=code/julia code/models/spin2_bidir/check.jl --full
julia --project=code/julia code/models/spin2_bidir/test/runtests.jl
```

## What is rigorous

The fast checker verifies the exact reflection-positivity identity, the local
source hashes, trial and bound fingerprints, and the rational comparisons.
The full checker also recomputes the enclosed auxiliary heat traces and
insertion quotients on the dyadic inputs. See [METHOD.md](METHOD.md) for
the reduction, its hypotheses, the polar-factor estimate and the treatment
of omitted eigenvalues.

The arithmetic uses exact integers and rationals, interval arithmetic, and
IEEE binary64 with round-to-nearest, gradual underflow and the standard
dot-product error bound, allowing arbitrary summation order and FMA.
Floating-point optimization, gradients and mode selection are diagnostics
only. Numerical proposals can vary with platform. No part of this pilot is a
Lean proof of the spin-2 seed inequalities.

## Layout

- [IDEAS.md](IDEAS.md) and [METHOD.md](METHOD.md) describe the alternatives
  and the mathematical argument.
- [HalfChain.jl](src/HalfChain.jl), [Search.jl](src/Search.jl) and
  [Modes.jl](src/Modes.jl) construct trial proposals.
- [Spatial.jl](src/Spatial.jl) uses the angular conventions of the sibling
  [transfer code](../spin2/scripts/paper_v/transfer/).
- [TraceBounds.jl](src/TraceBounds.jl) and [ModeBounds.jl](src/ModeBounds.jl)
  check auxiliary spectra and insertions.
- [Pilot.jl](src/Pilot.jl) uses the [scalar arithmetic](../spin2/scripts/paper_v/scalar/)
  to evaluate each conditional comparison.
- [scripts/](scripts/) holds the trial and enclosure drivers. [results/](results/)
  links to the stored study data. [check.jl](check.jl) replays the comparisons.
- [test/](test/) includes independent product-basis checks and deliberately
  incomplete trial eigenspaces.
