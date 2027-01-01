# Projected trace calculations for the spin-2 Heisenberg chain

**No certificate.** This pilot studies the periodic spin-2 Heisenberg
gap at unit exchange. It computes a projected trace bound using rings
of at most eight sites, then alternates thermal and spatial steps.
The input tensor for both directions comes from this repository.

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
gives a gap above $1/100$ under numerical and spectral hypotheses. Here
$F(n,\beta)$ denotes the **projected** trace at shift 4.761248 per site
in that argument. The calculation is independent of the trial archive
described in the [sibling study](../spin2/METHOD.md#julia-replay).
The trace at length 256 and the low-temperature comparisons needed for
the theorem remain open here.

For $\beta=3$ the three eighth moments and their stored enclosures are

| Sector | Lower | Upper |
|:---|---:|---:|
| Trivial | 1.602347389 | 1.602347508 |
| Nontrivial one-dimensional | 0.258884383 | 0.258884469 |
| Odd, with a half turn | 0.270947770 | 0.270947834 |

Squaring these upper bounds with multiplicities 1, 2 and 6 gives
$F(16,3)\le3.14203625$. Applying quartic filters to all moments of
orders two through eight gives $F(16,3)\le2.80968490$. We use the
weaker rational ceiling $28097/10000$ to start the comparisons.

The checker passes the actual output of each step to the next one.
Here are upper bounds for the periodic chain from the short spectra
and stored trial contractions, alongside the
[reference ceilings](../spin2/scripts/paper_v/scalar/tables.jl).

| Sites | $\beta$ | Projected trace upper bound | Reference |
|---:|---:|---:|---:|
| 16 | 5 | 2.88954377984676 | 3.1320857 |
| 24 | 5 | 2.50058714265137 | 2.7490799 |
| 24 | 7 | 2.56858337252819 | 2.7306938 |
| 36 | 7 | 2.31288477934109 | 2.4433044 |
| 36 | 10 | 2.25409961786127 | 2.3043140 |
| 54 | 10 | 2.0898941549791 | 2.1265296 |

The thermal trials use the comparison shift 4.761248. The last three
columns are energy upper bounds, first for the spin-two sector and
then for the two odd translation labels of the ring with a half turn.

| Sites | Singlet energy | Variance at most | Spin two | $k=n+1$ | $k=1$ |
|---:|:---|---:|---:|---:|---:|
| 16 | [-0.19588965, -0.19588962] | 0.00018122 | 0.73204582 | 0.89098195 | 1.13796608 |
| 24 | [-0.11974208, -0.11974204] | 0.00162070 | 0.56038744 | 0.59490583 | 0.81909948 |
| 36 | [-0.06993220, -0.06993216] | 0.00045099 | 0.44215371 | 0.41357559 | 0.64144361 |

The 24-site trial would give 2.78159234359379 from the reference
ceiling 2.7490799. Using the sharper preceding bound is essential
for this trial. At 36 sites the raw trial gives variance at most
0.01174396 and an insufficient trace bound of 2.47250817113551 at
$\beta=10$. The table uses a quadratic filter of the same singlet,
evaluated using moments through degree six.

### Individual length steps

Each row here **assumes** the incoming reference ceiling, independently
of the preceding rows. The separate estimate uses the variance only to
cap the leading weight. The coupled estimate retains the second singlet
weight forced by that same variance when maximizing over the remaining
mass. This closes the last length step under its stated assumption.

| $\beta$ | Sites | Incoming | Separate | Coupled | Reference |
|---:|:---:|---:|---:|---:|---:|
| 5 | 16 to 24 | 3.1320857 | 2.69606154019068 | 2.69398453612885 | 2.7490799 |
| 7 | 24 to 36 | 2.7306938 | 2.42313299627958 | 2.42011646287331 | 2.4433044 |
| 10 | 36 to 54 | 2.3043140 | 2.12663956724623 | 2.1188383765585 | 2.1265296 |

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

From the repository root with Julia 1.12, run

```sh
export OPENBLAS_NUM_THREADS=1
d=code/models/spin2_bidir
julia --project=code/julia "$d/check.jl"
julia --project=code/julia "$d/check.jl" --full
julia --project=code/julia "$d/test/runtests.jl"
```

For new inputs choose a writable scratch directory. The generator
rebuilds the projected moment enclosures from the Hamiltonian.
The searches propose dyadics, which can vary with platform. To check a
stored trial instead, use its study file as input to `measure_time.jl`
or supply the `trial` object alone to `measure.jl`.

```sh
julia --project=code/julia "$d/scripts/seed.jl" "$TMPDIR/moments.json"
for n in 16 24 36
do
    julia --project=code/julia "$d/scripts/search_time.jl" "$n" "$TMPDIR/mps$n.json"
    if [ "$n" = 36 ]; then
        julia --project=code/julia -e '
            using CertifiedGaps.Results: read_result, write_result
            t = read_result(ARGS[1])
            t[2] = "6"
            write_result(ARGS[1], t)' "$TMPDIR/mps$n.json"
    fi
    julia --project=code/julia "$d/scripts/measure_time.jl" \
        "$TMPDIR/mps$n.json" "$TMPDIR/time$n.json"
done
julia --project=code/julia "$d/scripts/search.jl" 18 140 5 "$TMPDIR/proposal5.json"
julia --project=code/julia "$d/scripts/search.jl" 27 150 7 "$TMPDIR/proposal7.json"
julia --project=code/julia "$d/scripts/search.jl" 27 120 10 "$TMPDIR/proposal10.json"
for b in 5 7 10
do
    julia --project=code/julia "$d/scripts/measure.jl" \
        "$TMPDIR/proposal$b.json" "$TMPDIR/step$b.json"
done
```

On a shared Linux aarch64 worker the initial spectral computation took
818 s, plus 24 s for widening and storing the moments. The 16-site
search took 219 s and the replay of this proposal took 51 s. The two
larger thermal searches together with their enclosures took 482 s
in one Julia process. The filtered 36-site replay, including the
preceding scalar comparisons, took 257 s. The spatial searches took 156 s, 820 s and
482 s. Enclosing the original spatial proposals took 90 s, 395 s and
288 s. These times exclude queueing.
The quick check took 35 s and the tests took 132 s. The full check
includes the spectral computation and all six trial enclosures.

## What is rigorous

The fast checker verifies the exact reflection-positivity identity, the
local source hashes, input fingerprints and scalar comparisons. It uses
the saved moment enclosures and variational bounds. The full checker
also reconstructs the short-ring spectra, checks the thermal trials and
recomputes the enclosed auxiliary heat traces and insertion quotients.
See [METHOD.md](METHOD.md) for the transfer representation, polynomial
filters, multiplicity arguments and error bounds.

The arithmetic uses exact integers and rationals, integer balls with
Frobenius radii, interval arithmetic, and IEEE binary64 with
round-to-nearest, gradual underflow and the standard dot-product error
bound, allowing arbitrary summation order and FMA. The code checks
both the retained eigenvalues and an upper bound on the omitted heat
trace. Trial optimization, gradients and mode selection are floating-point
diagnostics. No part of this pilot is a Lean proof of the spin-2 inputs.

## Layout

- [IDEAS.md](IDEAS.md) and [METHOD.md](METHOD.md) give the route analysis
  and proof. [Reflection.jl](src/Reflection.jl) checks the local identity.
- [Initial.jl](src/Initial.jl) replays the projected moments using the
  [short-ring verifier](../spin2/scripts/paper_v/seed/).
- [HalfChain.jl](src/HalfChain.jl), [Search.jl](src/Search.jl) and
  [Modes.jl](src/Modes.jl) construct spatial trial proposals.
  [Spatial.jl](src/Spatial.jl) uses the angular conventions of the sibling
  [transfer code](../spin2/scripts/paper_v/transfer/).
- [TraceBounds.jl](src/TraceBounds.jl) and [ModeBounds.jl](src/ModeBounds.jl)
  check auxiliary spectra and insertions.
- [ThermalSearch.jl](src/ThermalSearch.jl) and
  [ChargedSearch.jl](src/ChargedSearch.jl) construct periodic trials.
  [Temporal.jl](src/Temporal.jl) checks them with the
  [cluster code](../spin2/scripts/paper_v/trials/) and charged verifier.
- [Pilot.jl](src/Pilot.jl) and [Coupled.jl](src/Coupled.jl) use the
  [scalar arithmetic](../spin2/scripts/paper_v/scalar/) to bound the trace.
- [scripts/](scripts/) holds the trial and enclosure drivers. [results/](results/)
  links to the stored study data. [check.jl](check.jl) replays the comparisons.
  The files in `src/` and `scripts/`, together with `check.jl`, are pinned by
  their SHA-256 hashes. The sibling code and core hashes are recorded
  separately for provenance, as is the starting tensor for the proposals.
- [test/](test/) includes independent product-basis checks, finite differences,
  synthetic spectra and deliberately incomplete trial eigenspaces.
