# Spin-1/2 Heisenberg chain in a staggered field

**Certified at $h = 1, 3/4, 1/2, 7/20, 1/4, 3/20$: a unique ground state and a uniform spectral
gap $\Delta_L \ge 1.302128, 1.025472, 0.709312, 0.484757, 0.308366, 0.079405$ for every even
chain length $L \ge 8$ sites.** The headline bounds come from coupled half-length seeds at
$n_0 = 12$ sites (complete verified 12-site spectra, rigorous Rayleigh–Ritz lower bounds on
$Z_{24}$ in two-site U(1) cell blocks via core `RitzBounds`, and verified 8- and 10-site finite
bridges). The five earlier $n_0 = 8$ complete-spectrum certificates (backing the Lean 4 theorems)
are kept unchanged in their certified numbers. Derivations, sector data and scaling are in
[`METHOD.md`](METHOD.md); the route memo is in [`IDEAS.md`](IDEAS.md).

| Staggered field $h$ | Seed $(n_0, \beta_0)$ | Certified gap $\Delta_L \ge$ | Lengths covered |
|---|---|---:|---|
| $1$ | $(12, 7)$ | $1.302128$ | every even $L \ge 8$ sites |
| $3/4$ | $(12, 57/8)$ | $1.025472$ | every even $L \ge 8$ sites |
| $1/2$ | $(12, 29/4)$ | $0.709312$ | every even $L \ge 8$ sites |
| $7/20$ | $(12, 15/2)$ | $0.484757$ | every even $L \ge 8$ sites |
| $1/4$ | $(12, 63/8)$ | $0.308366$ | every even $L \ge 8$ sites |
| $3/20$ | $(12, 9)$ | $0.079405$ | every even $L \ge 8$ sites |

## Model

We consider the periodic spin-1/2 antiferromagnetic Heisenberg chain in a staggered longitudinal
magnetic field $h$:
```math
H_L = \sum_{j=1}^L \mathbf{S}_j \cdot \mathbf{S}_{j+1} - h \sum_{j=1}^L (-1)^j S_j^z, \qquad \mathbf{S}_{L+1} \equiv \mathbf{S}_1,
```
with unit exchange coupling and $\mathbf{S}_j = \frac{1}{2}\boldsymbol{\sigma}_j$. The two-site
ring ($L = 2$) includes both bonds $(1, 2)$ and $(2, 1)$, as in the core convention. The field
has a two-site period. After the sublattice rotation below, the Hamiltonian is translation
invariant with a **one-spin unit cell** on every even ring. Lengths $L$ and $n_0$ therefore
count sites.

## Reflection positivity

**Frame.** Let $X = S^x$, $G_y = iS^y$ (real antisymmetric, `J` in `src/common.jl`) and
$Z = S^z$ be the exact rational matrices, and let $U = 2G_y = e^{i\pi S^y}$. The exact unitary
$V_L = \bigotimes_{j\ \mathrm{odd}} U_j$ (a $\pi$ rotation about $y$ on every odd site) maps
$H_L$ to the one-site ring
```math
V_L H_L V_L^\dagger = \sum_j h_{j,j+1} + \sum_j o_j, \qquad h = -(X \otimes X + G_y \otimes G_y + Z \otimes Z), \qquad o = -hZ,
```
because $U$ negates $S^x$ and $S^z$ and fixes $G_y$, and because
$S^y \otimes S^y = -G_y \otimes G_y$.
This is `site_model(h)`, the model stored in every certificate.
`test/runtests.jl` checks the rotation exactly with `RingModels.is_frame_change`: written in
two-site cells $(a, b) = (2x - 1, 2x)$, the physical chain is mapped by $U \otimes I$ onto
`cell_model(site_model(h), 2)` for every field, hence on every even ring.

**RP identity.** $`-h = \sum_{C \in \{X, G_y, Z\}} C \otimes \overline{C}`$ with real $C$, and
$o = -hZ$ is real and symmetric (`site_rp(h)`). The core verifies it exactly
(`RingModels.verify_rp`) when certifying and again in `check_certificate`.

**Lattice reflection.** The rotated bond is symmetric under the exchange of its two sites, so
`site_model` carries the lattice reflection $P = I$, which the core checks exactly. The seed
spectra do not use it. In two-site cells, every on-site map that mirrors the bond sends the cell
charge below to its negative, so the blocked model admits no reflection. Diagonalizing the site
model with its reflection and $S^z$ parity instead gives larger defects (see `METHOD.md`).

**Blocking used for the spectra.** In this frame only the $S^z$ parity is a one-site charge.
In two-site cells $(a, b)$, the rotated bond flips both spins of a pair together or neither, so
the cell charge $q = S^z_a - S^z_b$ (values $0, 1, -1, 0$ on
$\uparrow\uparrow, \uparrow\downarrow, \downarrow\uparrow, \downarrow\downarrow$) is conserved. It is minus the physical
magnetization of the cell. The core builds the exact cell model (`RingModels.cell_model`) and
diagonalizes rings of $n_0/2$ and $n_0$ cells in (cell charge, cell momentum) blocks. The
certificate stores this blocking, and `check_certificate` rebuilds it from the site model. No
on-site cell operator maps $q \to -q$, because spin flip reverses the field and the sublattice
exchange is not on-site, so no charge flip is used.

## Seeds and certified bounds

### Coupled $n_0 = 12$ seeds (`results/certificate_<h>_n12.json`)

By the coupling identity and $P_{\mathrm{s}}(12, \beta_0) \le 1$ (even $n_0$, reflection
positivity),
```math
\varepsilon_{\mathrm{s}} \ge 1 - \frac{Z_{24}(\beta_0)^-}{Z_{12}(\beta_0)^2}, \qquad
\varepsilon_\tau \ge 1 - \frac{Z_{24}(2\beta_0)^-}{Z_{12}(\beta_0)^4} \ge 1 - P_\tau(24, \beta_0),
```
with $Z_{12}$ enclosed from the complete verified 12-site blocked spectrum and $Z_{24}$ bounded
below by rigorous Rayleigh–Ritz upper bounds on 8 levels per block in $q = 0$ and 4 levels per
block in $q = \pm 1$ of the 24-site ring (12 two-site cells, 21 sparse blocks, complex Hermitian
at $0 < k < \pi$, max dimension $225{,}440$). Stored defects include an upward padding of
$10^{-8}$ (`defect_padding`) on the $10^{-15}$ grid so replays on other platforms stay below
them. Verified gaps of the 8- and 10-site rings (`finite_bridge`) exceed every certified bound,
so every certificate covers every even $L \ge 8$ sites.

| $h$ | Seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Exact chain $\Delta_L >$ | Verified $\Delta_8, \Delta_{10} \ge$ | 24-site Lanczos gap |
|---|---|---:|---:|---:|---:|---|---:|
| $1$ | $(12, 7)$ | $7.377 \times 10^{-6}$ | $4.920 \times 10^{-5}$ | $1.302128$ | $1.301223180$ | $1.87379, 1.87353$ | $1.873512$ |
| $3/4$ | $(12, 57/8)$ | $4.856 \times 10^{-5}$ | $2.988 \times 10^{-4}$ | $1.025472$ | $1.024583597$ | $1.57195, 1.57103$ | $1.570892$ |
| $1/2$ | $(12, 29/4)$ | $4.811 \times 10^{-4}$ | $2.570 \times 10^{-3}$ | $0.709312$ | $0.708438573$ | $1.23647, 1.23236$ | $1.231311$ |
| $7/20$ | $(12, 15/2)$ | $2.621 \times 10^{-3}$ | $1.122 \times 10^{-2}$ | $0.484757$ | $0.484334715$ | $1.00983, 0.99863$ | $0.994286$ |
| $1/4$ | $(12, 63/8)$ | $1.005 \times 10^{-2}$ | $3.501 \times 10^{-2}$ | $0.308366$ | $0.307964149$ | $0.84657, 0.82399$ | $0.811465$ |
| $3/20$ | $(12, 9)$ | $5.222 \times 10^{-2}$ | $1.333 \times 10^{-1}$ | $0.079405$ | $0.079317147$ | $0.68020, 0.63429$ | $0.594026$ |

### Complete-spectrum $n_0 = 8$ seeds (`results/certificate_<h>.json`, Lean 4 inputs)

| $h$ | Seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}} \ge 1 - P_{\mathrm{s}}(8, \beta_0)$ | $\varepsilon_\tau \ge 1 - P_\tau(16, \beta_0)$ | Interval bound $\Delta_L \ge$ | Exact chain bound $\Delta_L >$ | 16-site ED gap |
|---|---|---:|---:|---:|---:|---:|
| $1$ | $(8, 21/4)$ | $6.926 \times 10^{-4}$ | $7.284 \times 10^{-4}$ | $1.148970$ | $1.147763329$ | $1.87351193$ |
| $3/4$ | $(8, 21/4)$ | $2.342 \times 10^{-3}$ | $3.119 \times 10^{-3}$ | $0.890950$ | $0.889743689$ | $1.57089206$ |
| $1/2$ | $(8, 11/2)$ | $1.074 \times 10^{-2}$ | $1.115 \times 10^{-2}$ | $0.594821$ | $0.594245333$ | $1.23131976$ |
| $7/20$ | $(8, 23/4)$ | $3.265 \times 10^{-2}$ | $2.743 \times 10^{-2}$ | $0.383520$ | $0.383244983$ | $0.994380622$ |
| $1/4$ | $(8, 25/4)$ | $7.987 \times 10^{-2}$ | $4.476 \times 10^{-2}$ | $0.214491$ | $0.214238387$ | $0.812031433$ |

The exact seed defects are stored as `seed.eps_s` and `seed.eps_t` in
`results/certificate_<h>.json`. They are upper ends of the defect intervals, rounded up to the grid
$10^{-15}$. For $h = 1$ they are `27705127843//40000000000000` and
`364207460943//500000000000000`. The headline bounds are `interval_bound_decimal`
(`certified_gap_bound(εₛ, εₜ, β₀)`, outward-rounded interval arithmetic), rounded down to six
decimals. The certificate's claim `gap_lower_bound` is the strict exact rational chain bound
(`rational_gap_chain`), which is slightly smaller. Every $\varepsilon$ is at most the seed constant
hardcoded in `code/lean/CertifiedGaps/Models/StaggeredHeisenberg.lean` (first entries of `s` and `t`),
and `check.jl` checks this in exact rationals
(`GapCertificates.lean_points`). The 16-site exact diagonalization gaps
are floating-point references.

### Bounds proved in Lean

The certified bounds above come from Julia certificates; the Lean 4 theorems prove the doubling
step from the $n_0 = 8$ seeds, which they take as hypotheses, and give smaller numbers. The
leaderboard records (`code/leaderboard/Leaderboard/Records/StaggeredHeisenberg.lean`) use the
defects stored in the certificates; the model file
(`code/lean/CertifiedGaps/Models/StaggeredHeisenberg.lean`) was written with coarser rounded
defects and proves slightly less. All values are rounded down.

| $h$ | leaderboard record | model file |
|---|---:|---:|
| $1$ | $1.148250$ | $1.1475$ |
| $3/4$ | $0.890771$ | $0.8898$ |
| $1/2$ | $0.594775$ | $0.5939$ |
| $7/20$ | $0.383498$ | $0.3828$ |
| $1/4$ | $0.214477$ | $0.2138$ |

$h = 3/20$ has no Lean theorem.

## Reproduce

From the repository root, using Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`, in the core
environment (the model has no environment of its own):

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
# Coupled n₀ = 12 certificates (or one field: certify.jl '3//20' --ritz):
julia --project=code/julia code/models/heisenberg_staggered_field/certify.jl --ritz
# Complete n₀ = 8 certificates (or all 11 without flags):
julia --project=code/julia code/models/heisenberg_staggered_field/certify.jl --complete
julia --project=code/julia code/models/heisenberg_staggered_field/check.jl
julia --project=code/julia code/models/heisenberg_staggered_field/check.jl --full
julia --project=code/julia code/models/heisenberg_staggered_field/test/runtests.jl
# Exploratory floating-point / 24-site Ritz scans:
julia --project=code/julia code/models/heisenberg_staggered_field/scripts/scan.jl 16
julia --project=code/julia code/models/heisenberg_staggered_field/scripts/ritz_scan.jl
```

Measured run times (Julia 1.12, `OPENBLAS_NUM_THREADS=1`, 2-core ARM server, peak RSS 2.75 GB):
- `certify.jl --ritz` (or `scripts/ritz_scan.jl --compute`): 21 min wall time for all six
  24-site fields (188–281 s per field); `--reuse-partial` runs in 16 s;
- `check.jl` (fast): 35 s wall time for all 11 certificates (recomputes 12-site spectra and
  8-/10-site finite bridges against the SHA-256-pinned 24-site Ritz bounds);
- `check.jl --full`: 29.8 min (1789 s) wall time, re-verifying all five 8-/16-site complete
  spectra (103–139 s per field) and recomputing all six 24-site Rayleigh–Ritz partial spectra
  from scratch (188–242 s per field);
- `test/runtests.jl`: 48 tests, 41 s wall time.

## What is rigorous

- **Exact arithmetic:** the sublattice rotation (checked on two-site cells, hence on every
  even ring), the lattice reflection of the site model, the RP identity, the conservation of
  the cell charge, the exact cell model, the exact rational chain, and the comparison with the
  Lean seed constants.
- **IEEE binary64 + BLAS rounding model:** every block of the 8-, 10-, 12- and 16-site rings is
  enclosed by `CertifiedGaps.VerifiedSpectra.verified_eigen`. It bounds the residual and
  orthogonality defect of the LAPACK eigenvectors with a priori $\gamma_{N+8}$ (real blocks) or
  $\gamma_{2N+8}$ (complex blocks, four real GEMMs) dot-product bounds on Frobenius norms. For
  the 24-site coupled seeds, `CertifiedGaps.RitzBounds.partial_ring_spectrum` turns untrusted
  KrylovKit Lanczos vectors into rigorous Rayleigh–Ritz upper bounds (`ritz_upper_bounds`, four
  real sparse/dense products for complex Hermitian blocks, Courant–Fischer + Ostrowski + Weyl)
  under the same rounding model. The bounds hold for any summation order and with FMA, assume
  round-to-nearest, and cover gradual underflow. The block entries (phases, orbit norms) are
  enclosed in `IntervalArithmetic`. $\log Z$ is summed in interval arithmetic
  (`log_partition_enclosure` and `log_partition_lower`). The trusted base is the core
  (`code/julia/src`), `IntervalArithmetic`, and LAPACK/BLAS/KrylovKit used as untrusted
  proposers under that model.
- **Fast vs. full:** `check.jl` checks the exact parts with `GapCertificates.check_point`
  (model-local source hashes, model, RP data, seed, blocking and params against `src/common.jl`
  and `src/RitzSeeds.jl`, the Lean seed constants for $n_0 = 8$, the chain and the interval
  bound), recomputes the 12-site spectra and 8-/10-site finite bridges of the coupled seeds
  against the SHA-256-pinned 24-site Ritz bounds, and checks both summaries. `check.jl --full`
  also rebuilds every 8-/16-site spectrum and every 24-site Rayleigh–Ritz partial spectrum from
  scratch and requires the fresh defects to be at most the stored $\varepsilon$.
- **Floating point only:** `scripts/scan.jl`, `scripts/ritz_scan.jl` gap diagnostics, the
  16-site and 24-site reference gaps, and the 20-site candidate seeds in `METHOD.md`.

## Layout

Stored results live in [`data/models/heisenberg_staggered_field/`](../../../data/models/heisenberg_staggered_field/);
this directory's `results/` is a relative symlink to that canonical location.

- `certify.jl`: certifies `SEEDS` ($n_0 = 8$, `--complete`) and `RITZ_POINTS` ($n_0 = 12$,
  `--ritz`, optional `--reuse-partial`), writing certificates and summaries.
- `check.jl`: checks all 11 certificates, frame identities, finite bridges, and both summaries
  (`--full` replays all spectra and 24-site Ritz bounds from scratch).
- `src/common.jl`: the frame (`U`, physical and rotated bonds), `site_model`, `site_rp`,
  `BLOCKING`, `SOURCES`, `SEEDS`, and `point(h)`.
- `src/RitzSeeds.jl`, `src/ritz_points.jl`: coupled $n_0 = 12$ Ritz seed configuration,
  24-site partial spectrum builder, and verified $L \in \{8, 10\}$ finite bridge.
- `scripts/scan.jl`: floating-point seed scan (`float_ring_spectrum` up to 16 sites, Lanczos
  beyond).
- `scripts/ritz_scan.jl`: scans $\beta_0$ on the $1/8$ grid from 24-site Ritz bounds.
- `scripts/refresh_metadata.jl`: refreshes only `metadata` of the five $n_0 = 8$ certificates
  while verifying exact equality of every non-metadata field.
- `test/runtests.jl`: exact frame, RP, reflection, blocking, verified spectra, coupled-seed,
  finite-bridge, and tampering tests.
- `results/certificate_<h>.json`, `results/summary.json`: complete-spectrum $n_0 = 8$
  certificates (backing the Lean 4 theorems) and summary.
- `results/certificate_<h>_n12.json`, `results/partial_<h>_L24.json`,
  `results/ritz_summary.json`: coupled $n_0 = 12$ certificates, SHA-256-pinned 24-site
  Rayleigh–Ritz upper bounds, and summary.
- `METHOD.md`, `IDEAS.md`: method details and the route memo.

No file is hash-pinned by its working-tree path; `src/ritz_points.jl` is deliberately outside
`SOURCES` so adding new coupled points does not invalidate earlier certificates.

## History

- Added coupled $n_0 = 12$ seeds (`src/RitzSeeds.jl`, core complex Hermitian `RitzBounds` and
  blocked `coupled_seed_bounds`) tightening all five existing fields ($h = 1 \to 1.302128$,
  $3/4 \to 1.025472$, $1/2 \to 0.709312$, $7/20 \to 0.484757$, $1/4 \to 0.308366$) and
  certifying $h = 3/20$ ($\Delta_L \ge 0.079405$), all covering every even $L \ge 8$ via
  verified 8- and 10-site finite bridges. The five $n_0 = 8$ certificates kept every certified
  number identical to before (metadata refreshed via `scripts/refresh_metadata.jl`).

- The certificates were first produced by a model-local pipeline: two-site translation momentum
  and $S^z$ blocks in the physical frame, a local residual/polar enclosure with $\gamma_{32d+32}$
  bounds, and a local $\log Z$. A shared-core cross-check at $h = 1$ used only the $S^z$ parity
  (about 12 min).
- The local pipeline was replaced by the shared core. Each point is now a core certificate on the
  one-site rotated model with a two-site U(1) blocking. All certificates were regenerated at
  the same seeds. Every $\varepsilon$ decreased (for example, at $h = 1$,
  $\varepsilon_{\mathrm{s}}$ went from $6.937 \times 10^{-4}$ to $6.926 \times 10^{-4}$ and
  $\varepsilon_\tau$ from $7.326 \times 10^{-4}$ to $7.284 \times 10^{-4}$). The interval bounds
  rose: $1.148261 \to 1.148970$, $0.890782 \to 0.890950$, $0.594785 \to 0.594821$,
  $0.383508 \to 0.383520$ and $0.214486 \to 0.214491$. The spectral replay and audit scripts
  and their summaries were retired with the local enclosure, and the model now runs in the core
  environment (`--project=code/julia`) instead of its own.
- The model was moved onto the core drivers `certify_point`, `check_point`, `certificate_row`,
  `lean_points` and `float_ring_spectrum`; `check.jl` no longer runs the tests, the frame test
  uses `is_frame_change` on two-site cells, the site model records its reflection $P = I$, and
  every certificate records `params`. The regenerated certificates have exactly the same seeds,
  defects and bounds.
