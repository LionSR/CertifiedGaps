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

Each row assumes the incoming ceiling from the
[scalar path](../spin2/scripts/paper_v/scalar/tables.jl). The outgoing
column is a rational upper bound on the projected trace at the new length
and the same inverse temperature, at shift 4.761248 per site. The last
column is the corresponding reference ceiling. A thermal step, which
remains unverified here, separates consecutive rows.

| $\beta$ | Sites | Incoming | Outgoing | Reference |
|---:|:---:|---:|---:|---:|
| 5 | 16 to 24 | 3.1320857 | 2.69606154019068 | 2.7490799 |
| 7 | 24 to 36 | 2.7306938 | 2.42313299627958 | 2.4433044 |
| 10 | 36 to 54 | 2.3043140 | 2.12663956724623 | 2.1265296 |

The last row misses its target when the variance and mass bounds
are used separately.

The auxiliary inputs below use the spatial shift 4.7612463. The last three
columns give lower bounds on the static quintet quotient and the magnitudes
of the negative and positive twisted quotients. The intervals and bounds
are for the specific stored trials.

| $\beta$ | Dimension | Rayleigh interval | Variance at most | Quintet | Negative | Positive |
|---:|---:|:---|---:|---:|---:|---:|
| 5 | 78 | [1.03053159, 1.03053162] | 0.00000852 | 0.87580536 | 0.86486197 | 0.81725014 |
| 7 | 115 | [1.01971655, 1.01971658] | 0.00000609 | 0.89865873 | 0.90164971 | 0.86003049 |
| 10 | 115 | [1.01180032, 1.01180035] | 0.00002131 | 0.91676195 | 0.92964356 | 0.89103071 |

## Reproduce

From the repository root with Julia 1.12 and one BLAS thread, run

```sh
export OPENBLAS_NUM_THREADS=1
julia --project=code/julia code/models/spin2_bidir/check.jl
julia --project=code/julia code/models/spin2_bidir/check.jl --full
julia --project=code/julia code/models/spin2_bidir/test/runtests.jl
```

For fresh proposals and a separate replay, choose a writable scratch directory.
The optimization does not need to reproduce the same dyadic parameters.

```sh
d=code/models/spin2_bidir
julia --project=code/julia "$d/scripts/search.jl" 18 140 5 "$TMPDIR/proposal5.json"
julia --project=code/julia "$d/scripts/search.jl" 27 150 7 "$TMPDIR/proposal7.json"
julia --project=code/julia "$d/scripts/search.jl" 27 120 10 "$TMPDIR/proposal10.json"
for b in 5 7 10
do
    julia --project=code/julia "$d/scripts/measure.jl" \
        "$TMPDIR/proposal$b.json" "$TMPDIR/step$b.json"
done
```

On a shared Linux aarch64 worker with Julia 1.12 the searches took 156 s,
820 s and 482 s. Enclosing the resulting proposals took 90 s, 395 s and
288 s. The test suite took 98 s and the fast checker took 13 s.
These times exclude queueing.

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
  The files in `src/` and `scripts/`, together with `check.jl`, are pinned by
  their SHA-256 hashes. The sibling code, initial tensor and core hashes
  are recorded separately for provenance.
- [test/](test/) includes independent product-basis checks and deliberately
  incomplete trial eigenspaces.
