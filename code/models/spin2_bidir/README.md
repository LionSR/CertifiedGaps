# Spin-2 Heisenberg chain on even rings

The computer-assisted bound is $\Delta_L>3/200$ on every even
periodic ring of at least 320 sites. The proof starts with spectra
of rings of at most eight sites, bounds a projected trace at length
256, then recovers ordinary spatial and thermal purities. A separate
finite comparison covers the lengths below the ordinary seed.

| Parameter | Seed $(n_0,\beta_0)$ | Certified gap ≥ | Lengths covered |
|---|---:|---:|---|
| Unit exchange | $(139968,18225)$ | $0.015$ (strict) | Even $L\ge320$ |

## Model

The unit cell is a single spin two. The physical length $L$ counts sites.
Use unit exchange, periodic boundary conditions and zero on-site field,

```math
H_L=\sum_{j=1}^L \mathbf S_j\cdot\mathbf S_{j+1},\qquad
\mathbf S_{L+1}=\mathbf S_1,\qquad \mathbf S_j^2=6I.
```

[Todo and Kato](https://arxiv.org/abs/cond-mat/9911047) estimate
a gap of about 0.0892. [IDEAS.md](IDEAS.md) discusses earlier
computer-assisted lower bounds.

## Reflection positivity

Represent a spin two on the real symmetric traceless $3\times3$ matrices.
If $(J_a)_{bc}=\epsilon_{abc}$, the operators $G_a Q=J_a Q-QJ_a$ are
real antisymmetric in a Frobenius-orthonormal basis. With $G_a=i S^a$,

```math
-h=\sum_{a=x,y,z}G_a\otimes\overline{G_a}.
```

[Reflection.jl](src/Reflection.jl) checks the identity, the spin commutators
and the Casimir in an orthogonal rational basis with its exact Gram matrix.

## Seeds and certified bounds

Write $a=-\lim E_0(L)/L$. The energy trial gives $a>4.761248205$.
Use the [projected trace of Paper V](../spin2/METHOD.md#paper-v-projected-trace),
which retains states fixed by three coordinate half turns and adds
$3/2$ times the odd magnetic sector of a ring with a half turn at
the seam. The subscript on $F$ denotes the energy shift per site.

### Finite calculation

At $\kappa=4.761248$, quartic filters applied to the moments of
orders two through eight give $F_\kappa(16,3)\le2.80968490$.
Start at the rational ceiling $28097/10000$. Each row below uses
the actual output of the preceding step.

| Sites | Inverse temperature | Upper bound on $F_\kappa$ |
|---:|---:|---:|
| 16 | 5 | 2.88954377984676 |
| 24 | 5 | 2.50058714265137 |
| 24 | 7 | 2.56858337252819 |
| 36 | 7 | 2.31288477934109 |
| 36 | 10 | 2.25409961786127 |
| 54 | 10 | 2.0898941549791 |
| 54 | 15 | 1.92781450273444 |
| 80 | 15 | 1.75489837389413 |
| 80 | 22 | 1.6102952135589 |
| 160 | 22 | 1.55492475920731 |
| 160 | 32 | 1.24143076377358 |
| 256 | 32 | 1.3307880755638 |
| 256 | 72 | 1.06274152423361 |

These bounds supply the three numerical inequalities of
[the conditional Lean theorem](../../lean/CertifiedGaps/SpinTwoHeisenberg/Gap.lean)
for a gap above $1/100$ at even $L\ge512$. The trials come from
the repository's own dimension-295 tensor and require no archived
proposals. The ordinary trace at length 256 and inverse temperature
64 in [the earlier study](../spin2/README.md#result) remains a
separate question.

### From the projection to ordinary purities

For the stronger bound, use $F_a(256,32)\le1.338$ and repeat
the final thermal comparison at two other inverse temperatures.
The checker verifies $F_a(256,60)\le1.068$ and
$F_a(256,100)\le1.0437^{5/3}$. Use these two bounds separately
for the two directions of the power sum comparison. The missing
spin-one multiplets are controlled by applying Jensen's inequality
to both distributed twists on a whole family of orthogonal states.
This yields upper bounds on ordinary partition functions even at
lengths far beyond those of the trials.

Put $n_0=139968$, $\beta_0=18225$, $z=(1/40000000)^{16}$.
For $Z_a(L,t)=\exp(-aLt)Z_L(t)$ the resulting enclosures are

```math
\begin{aligned}
0&\le\log Z_a(n_0,\beta_0)\le 10z,\\
0&\le\log Z_a(2n_0,\beta_0)\le 10z,\\
0&\le\log Z_a(2n_0,2\beta_0)\le 10z^2.
\end{aligned}
```

The exact spatial and thermal defect ceilings are both $20z$.
The 48-step interval bound exceeds $3/200$ for even $L\ge n_0$.
Between 320 sites and $n_0$ the spectral weight test gives the
same strict inequality. It uses the ground energy of the four-site
transverse chain to bound the cost of the twist. See
[the deduction](METHOD.md#from-projected-traces-to-an-ordinary-seed)
for both parts of the bound.

## Reproduce

From the repository root with Julia 1.12, use

```sh
export OPENBLAS_NUM_THREADS=1
d=code/models/spin2_bidir
julia --project=code/julia "$d/check.jl"
julia --project=code/julia "$d/test/runtests.jl"
julia --project=code/julia "$d/check.jl" --full
out=$(mktemp -d)
julia --project=code/julia "$d/certify.jl" "$out"
```

On a shared Linux aarch64 worker the quick check took 57 s and
the 287 tests took 187 s. Rebuilding the inputs and combined
certificate in batches took about 95 min including compilation and
an intermediate search. The full check took 1 h 29 min 31 s in
one process, with peak resident memory about 3.34 GiB. The full
run used a Julia heap size hint of 1900 MB. The timings include
compilation. The arithmetic requires correctly rounded interval
elementary functions on the host platform.

The generator takes the dyadic trials from the tracked files,
recomputes the enclosures and writes the combined certificate
last. To rebuild selected parts, append their names to the command,
for example `bulk long`. The final `certificate` step requires all
thirteen enclosure files in the chosen directory.
The search programs under [scripts/](scripts/) give alternative
proposals. For example, the following commands search for the
two largest spatial trials and enclose their moments.

```sh
julia --project=code/julia "$d/scripts/search.jl" 27 100 15 "$out/new15.json"
julia --project=code/julia "$d/scripts/search.jl" 32 80 22 "$out/new22.json"
for b in 15 22
do
    julia --project=code/julia "$d/scripts/measure.jl" \
        "$out/new$b.json" "$out/step$b.json"
done
```

## What is rigorous

The fast checker verifies the exact reflection-positivity identity,
model-local source hashes, trial fingerprints and enclosure file hashes.
It recomputes the bulk energy inequality in exact arithmetic and checks
the projected trace comparisons, both directional bounds, the recovery
of the ordinary seed, the interval recurrence and the tests at smaller
lengths. It relies on stored spectral and trial enclosures.
The full checker additionally reconstructs the short-ring spectra
and checks every trial from its saved dyadic coefficients.

The trusted base includes integer and rational arithmetic, integer
balls with Frobenius radii, interval arithmetic, 256-bit MPFR
arithmetic and IEEE binary64 with round-to-nearest, gradual underflow
and the standard dot-product error bound, allowing arbitrary summation
order and FMA. [METHOD.md](METHOD.md) gives the analytic reductions,
symmetry counts, residual estimates and rounding allowances.
The trial searches, gradients and unverified spectral proposals
are floating-point diagnostics. The numerical inputs and the deductions
in this directory have no Lean verification.

## Layout

- [IDEAS.md](IDEAS.md) and [METHOD.md](METHOD.md) give the route analysis
  and proof. [Reflection.jl](src/Reflection.jl) checks the local identity.
- [Initial.jl](src/Initial.jl) replays the projected moments using the
  [short-ring verifier](../spin2/scripts/paper_v/seed/).
- [HalfChain.jl](src/HalfChain.jl), [Search.jl](src/Search.jl) and
  [Modes.jl](src/Modes.jl) construct spatial trial proposals.
  [Spatial.jl](src/Spatial.jl) uses the angular conventions of the sibling
  [transfer code](../spin2/scripts/paper_v/transfer/).
- [TraceBounds.jl](src/TraceBounds.jl), [Krylov.jl](src/Krylov.jl) and
  [ModeBounds.jl](src/ModeBounds.jl) check auxiliary spectra and insertions.
- [ThermalSearch.jl](src/ThermalSearch.jl), [ChargedSearch.jl](src/ChargedSearch.jl),
  [BulkSearch.jl](src/BulkSearch.jl) and [TwistSearch.jl](src/TwistSearch.jl)
  construct thermal trials. [Temporal.jl](src/Temporal.jl),
  [Middle.jl](src/Middle.jl), [Long.jl](src/Long.jl) and
  [Twists.jl](src/Twists.jl) check them using the sibling
  [contractions](../spin2/scripts/paper_v/trials/).
  [Bulk.jl](src/Bulk.jl) verifies the bulk energy bound.
- [Pilot.jl](src/Pilot.jl) and [Coupled.jl](src/Coupled.jl) use the
  [scalar arithmetic](../spin2/scripts/paper_v/scalar/) to bound the trace.
  [ProjectedGap.jl](src/ProjectedGap.jl) combines the inputs and checks
  the remaining scalar inequalities.
- [results/](results/) links to the thirteen enclosure files and
  [certificate.json](results/certificate.json). Files in `src/` and
  `scripts/`, together with `check.jl` and `certify.jl`, are pinned by SHA-256.
  The sibling code and core hashes are recorded separately for provenance,
  as is the starting tensor for the proposals.
- [test/](test/) includes independent product-basis checks, finite differences,
  synthetic spectra and deliberately incomplete trial eigenspaces.
