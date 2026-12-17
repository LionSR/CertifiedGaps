# Spin-½ XXZ chain in a staggered field

This module certifies uniform spectral gaps for the spin-½ XXZ chain in a staggered longitudinal
field across eight parameter points spanning both the easy-plane ($\Delta = 1/2$) and easy-axis
($\Delta = 2, 3$) regimes away from the isotropic $\mathrm{SU}(2)$ point $\Delta = 1$, each with
a unique ground state, for every even ring length $L \ge 4$ sites. The certificates are produced
by the shared core (`CertifiedGaps.GapCertificates.certify_point`) from complete verified spectra
at seed length $n_0 = 8$ ($L = 8$ and $L = 16$ spins) with two-site U(1) blocking, together with
verified gaps of the $L = 4$ and $L = 6$ rings (`finite_bridge`). Method and scans:
[`METHOD.md`](METHOD.md); route analysis: [`IDEAS.md`](IDEAS.md).

| $(\Delta, h)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/2, 1)$ | $(8, 49/8)$ | 0.829353617 | every even $L \ge 4$ |
| $(1/2, 1/2)$ | $(8, 55/8)$ | 0.335712998 | every even $L \ge 4$ |
| $(2, 1)$ | $(8, 4)$ | 1.841633686 | every even $L \ge 4$ |
| $(2, 1/2)$ | $(8, 33/8)$ | 1.200001410 | every even $L \ge 4$ |
| $(2, 1/4)$ | $(8, 35/8)$ | 0.706359935 | every even $L \ge 4$ |
| $(2, 1/8)$ | $(8, 5)$ | 0.277289321 | every even $L \ge 4$ |
| $(3, 1/2)$ | $(8, 27/8)$ | 1.871078032 | every even $L \ge 4$ |
| $(3, 1/8)$ | $(8, 39/8)$ | 0.501452063 | every even $L \ge 4$ |

## Model

On a periodic ring of even length $L$ spin-½ sites ($d = 2$, lengths $L$ count sites),

```math
H_L = \sum_{j=1}^L \bigl(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\bigr)
      - h \sum_{j=1}^L (-1)^j S_j^z,
```

with anisotropy $\Delta > 0$ and staggered field $h > 0$. The isotropic point $\Delta = 1$ is
certified in [`code/models/heisenberg_staggered_field/`](../heisenberg_staggered_field/). For
$0 < \Delta < 1$ the $h = 0$ chain is a gapless Luttinger liquid and $h > 0$ opens a gap; for
$\Delta > 1$ the $h = 0$ chain has a twofold-degenerate Néel ground state and any $h > 0$ selects
a unique gapped Néel ground state.

**Sublattice-rotated frame.** Applying the $\pi$ rotation $U = e^{i\pi S^y} = 2i S^y$ to every
odd site on an even ring reverses $S^x$ and $S^z$ while fixing $J = iS^y$ (real antisymmetric).
This transforms the staggered field into a uniform field $o = -h S^z$ and the bond into
$`h_{\mathrm{rot}} = -(S^x \otimes S^x + J \otimes J + \Delta\, S^z \otimes S^z)`$, giving a
one-site translation-invariant `RingModel` (`XXZStaggered.site_model(Δ, h)`). For verified seed
spectra, grouping into two-spin cells (`XXZStaggered.BLOCKING`) conserves the U(1) cell charge
$q = S_a^z - S_b^z$ (minus the physical $S^z$ of the cell), splitting the 16-site ring into
blocks of at most $1{,}620$ states. `check.jl` and `test/runtests.jl` verify the exact two-site
cell frame change `U_ODD ⊗ I2` from `physical_cell_model` over `Rational{BigInt}` via
`is_frame_change`.

## Reflection positivity

In the rotated frame, the real factors $C_1 = S^x$, $C_2 = J = iS^y$, and $C_3 = S^z$ with
positive rational weights $`w = [1, 1, \Delta]`$ satisfy

```math
-h_{\mathrm{rot}} = S^x \otimes S^x + J \otimes J + \Delta\, S^z \otimes S^z
```

identically over `Rational{BigInt}` for every rational $\Delta > 0$ ($F = I$, single-site cell),
and $o = -h S^z$ is real diagonal. `XXZStaggered.site_rp` passes these factors and weights to the
core `rp_certificate`, whose `verify_rp` checks the identity exactly; every stored certificate
records them and `check.jl` re-verifies them.

## Seeds and certified bounds

Complete-spectrum seeds at $n_0 = 8$ sites ($L = 8$ and $L = 16$, `XXZStaggered.POINTS`,
certificates `results/certificate_D<Δ>_h<h>.json`), with stored defects padded upward by $10^{-8}$
(`defect_padding`, a valid weakening to absorb platform-dependent LAPACK eigenpair radii).

| $(\Delta, h)$ | seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | certified gap $\ge$ (interval) | exact chain bound | $L=4, 6$ bridge $\ge$ | 16-site gap (ED) |
|---|---|---:|---:|---:|---:|---:|---:|
| $(1/2, 1)$ | $(8, 49/8)$ | 0.001704091535736 | 0.001966914177899 | 0.829353617 | $> 0.828319267$ | 1.4316224 | 1.4281 |
| $(1/2, 1/2)$ | $(8, 55/8)$ | 0.030112609692369 | 0.024489342268560 | 0.335712998 | $> 0.335252241$ | 0.8728351 | 0.8451 |
| $(2, 1)$ | $(8, 4)$ | 0.000151312179217 | 0.000220767312573 | 1.841633686 | $> 1.840049836$ | 2.8009923 | 2.7983 |
| $(2, 1/2)$ | $(8, 33/8)$ | 0.001902500526177 | 0.002272664485013 | 1.200001410 | $> 1.198465556$ | 1.8722397 | 2.0875 |
| $(2, 1/4)$ | $(8, 35/8)$ | 0.015353035227321 | 0.010446734912866 | 0.706359935 | $> 0.705635890$ | 1.1365822 | 1.5850 |
| $(2, 1/8)$ | $(8, 5)$ | 0.091205878616246 | 0.021912688416923 | 0.277289321 | $> 0.276972551$ | 0.7348232 | 1.2240 |
| $(3, 1/2)$ | $(8, 27/8)$ | 0.000478476505855 | 0.000591306406880 | 1.871078032 | $> 1.869200877$ | 1.9219254 | 3.0061 |
| $(3, 1/8)$ | $(8, 39/8)$ | 0.040224139655387 | 0.000790669599678 | 0.501452063 | $> 0.500802278$ | 0.7174366 | 1.7636 |

The headline is the outward-rounded interval bound `interval_bound_decimal` of
`certified_gap_bound(εₛ, εₜ, β₀)` (rounded down above); `gap_lower_bound` is the slightly
smaller exact rational doubling-chain bound. Both hold for every even $L \ge 8$. Each certificate
also stores `finite_bridge`, outward bounds on the spectral gaps of the $L = 4$ and $L = 6$
rings from their complete verified spectra; both exceed the certified bound (the smaller of the
two is listed above), extending every claim to every even $L \ge 4$. At $(1/2, 1/4)$, no
admissible $n_0 = 8$ seed exists.

## Reproduce

From the repository root, with Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`, in the shared core
environment:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/xxz_staggered_field/certify.jl            # all 8 points
julia --project=code/julia code/models/xxz_staggered_field/certify.jl 2//1 1//2  # one point
julia --project=code/julia code/models/xxz_staggered_field/check.jl              # fast checker
julia --project=code/julia code/models/xxz_staggered_field/check.jl --full       # + fresh spectra
julia --project=code/julia code/models/xxz_staggered_field/test/runtests.jl      # unit tests
julia --project=code/julia code/models/xxz_staggered_field/scripts/scan.jl       # seed scan
```

Measured run times on a 2-core ARM Linux host (`OPENBLAS_NUM_THREADS=1`, Julia 1.12.7):

- `certify.jl` (all 8 points from scratch): 14 min 02 s wall (~100 s per point), peak RSS 1.45 GB;
- `check.jl` (fast): 30.1 s wall (re-verifies sublattice frame change, RP, chains, interval
  bounds, and fresh $L = 4, 6$ bridges);
- `check.jl --full`: 808 s CPU (1 h 09 m wall on a loaded shared host), peak RSS 1.50 GB
  (recomputes complete verified 8- and 16-site spectra for all 8 points and confirms fresh
  defects lie strictly below the stored padded values);
- `test/runtests.jl`: 85 assertions passed in 24.7 s wall;
- `scripts/scan.jl`: 7 min 25 s wall (11 grid points), peak RSS 1.10 GB.

## What is rigorous

- **Rigorous:** the exact two-site sublattice frame change `is_frame_change` and exact
  reflection-positivity identity $-h_{\mathrm{rot}} = S^x \otimes S^x + J \otimes J + \Delta\,
  S^z \otimes S^z$ over `Rational{BigInt}`; complete verified spectra of the 4-, 6-, 8-, and
  16-site rings via `CertifiedGaps.VerifiedSpectra` using two-site U(1) cell blocking
  (`charge = [0, 1, -1, 0]`, `modulus = 0`, blocks of dimension at most $1{,}620$, enclosed by
  `verified_eigen` with four real GEMMs per complex product and explicit a priori $\gamma_{2N+8}$
  binary64 rounding bounds, polar/Ostrowski and Weyl enclosures); interval-arithmetic $\log Z$
  enclosures; outward-rounded seed defects padded by $10^{-8}$; exact rational doubling chain and
  interval `certified_gap_bound`; and verified $L = 4, 6$ `finite_bridge` gap enclosures. Trusted
  base: IEEE binary64 round-to-nearest with gradual underflow, standard (non-fast-math)
  BLAS/LAPACK producing finite output, `IntervalArithmetic`, and the repository's two-purity
  theorem.
- **Fast vs. full verification:** `check.jl` checks pinned source hashes (`XXZStaggered.SOURCES`),
  exact sublattice frame change, exact model/RP/seed/blocking/param equality, exact chain and
  interval bound, and fresh $L = 4, 6$ bridges, trusting the stored seed defect enclosures as
  written by `certify.jl`. `check.jl --full` recomputes the complete verified 8- and 16-site
  spectra from scratch for every point and requires the fresh defects to be at most the stored
  padded ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  16-site ED reference gaps, and the negative diagnostic at $(1/2, 1/4)$.

## Layout

Stored results live in
[`data/models/xxz_staggered_field/`](../../../data/models/xxz_staggered_field/); this directory's
`results/` is a relative symlink to that canonical location.

- `src/XXZStaggered.jl`: physical and rotated models, sublattice rotation `U_ODD`, exact RP
  certificate (`site_rp`), two-site U(1) `BLOCKING`, `finite_bridge`, file names, and pinned
  `SOURCES`.
- `src/points.jl`: list of certified parameter points `POINTS` (unpinned so adding a point leaves
  existing certificates valid).
- `certify.jl`, `check.jl`: certificate generator and standalone checker (pinned in `SOURCES`).
- `scripts/scan.jl`: floating-point screening of complete $n_0 = 8$ seeds across $(\Delta, h)$.
- `test/runtests.jl`: sublattice rotation and RP checks, blocked verified spectra vs. independent
  physical full Hamiltonian at $L \in \{4, 6\}$, and $L \in \{4, 6\}$ bridge checks.
- `results/certificate_D<Δ>_h<h>.json`: core-format gap certificates.
