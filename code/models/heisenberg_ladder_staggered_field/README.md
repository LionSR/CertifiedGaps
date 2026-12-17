# Two-leg spin-1/2 Heisenberg ladder in a staggered field

Certified uniform spectral gaps for the periodic two-leg spin-1/2 Heisenberg ladder in a
checkerboard staggered Néel field across $J_\perp \in \{1/2, 1, 2\}$ (including the isotropic
ladder $J_\perp = 1$), using coupled half-length $n_0 = 4$ rung seeds ($L = 4$ complete verified
spectra plus $L = 8$ sparse Rayleigh–Ritz lower bounds). At each point, Lean 4 proves a bound for the physical staggered-field ladder spectrum from
the seed inequalities, covering every even ring of
$L \ge 4$ rungs ($N = 2L \ge 8$ spins).

| $(J_\perp, h)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/2, 3)$ | $(4, 2)$ | $1.604232$ | even $L \ge 4$ rungs |
| $(1/2, 2)$ | $(4, 9/4)$ | $0.906538$ | even $L \ge 4$ rungs |
| $(1/2, 3/2)$ | $(4, 5/2)$ | $0.515792$ | even $L \ge 4$ rungs |
| $(1, 3)$ | $(4, 7/4)$ | $1.780639$ | even $L \ge 4$ rungs |
| $(1, 2)$ | $(4, 9/4)$ | $1.054411$ | even $L \ge 4$ rungs |
| $(1, 3/2)$ | $(4, 9/4)$ | $0.673425$ | even $L \ge 4$ rungs |
| $(1, 1)$ | $(4, 11/4)$ | $0.196731$ | even $L \ge 4$ rungs |
| $(2, 3)$ | $(4, 7/4)$ | $2.107739$ | even $L \ge 4$ rungs |
| $(2, 2)$ | $(4, 2)$ | $1.368167$ | even $L \ge 4$ rungs |
| $(2, 3/2)$ | $(4, 2)$ | $0.971106$ | even $L \ge 4$ rungs |
| $(2, 1)$ | $(4, 9/4)$ | $0.512869$ | even $L \ge 4$ rungs |
| $(2, 3/4)$ | $(4, 5/2)$ | $0.211992$ | even $L \ge 4$ rungs |

## Model

The Hamiltonian on a periodic ring of $L$ two-spin rungs ($N = 2L$ spin-½ sites, cell dimension
$d = 4$, legs $a \in \{1, 2\}$) is

```math
H_L = \sum_{j=1}^L \sum_{a=1}^2 \mathbf{S}_{a,j} \cdot \mathbf{S}_{a,j+1}
  + J_\perp \sum_{j=1}^L \mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j}
  + h \sum_{j=1}^L (-1)^j \big(S_{1,j}^z - S_{2,j}^z\big),
\qquad J_\perp > 0,\quad h > 0,
```

with periodic boundary conditions $L + 1 \equiv 1$. Ring lengths $L$ and the seed length $n_0$
count two-spin rungs ($N = 2L$ spins).

## Reflection positivity

On every even ring, conjugating $H_L$ by the checkerboard sublattice rotation
$U = \prod_{(1,j): j\text{ odd}} e^{i\pi S^y} \prod_{(2,j): j\text{ even}} e^{i\pi S^y}$
maps every bond onto $-(X \otimes X + A \otimes A + Z \otimes Z)$ (with real $X = S^x$,
$A = i S^y$, $Z = S^z$) and turns the checkerboard staggered field into a uniform real diagonal
on-site field $+h (Z \otimes I_2 + I_2 \otimes Z)$:

```math
-h_{\mathrm{leg}} = \sum_{a=1}^2 \big(X_a \otimes X_a + A_a \otimes A_a + Z_a \otimes Z_a\big),
\qquad o = -J_\perp (X \otimes X + A \otimes A + Z \otimes Z) + h (Z \otimes I_2 + I_2 \otimes Z),
```

with trivial internal cell reflection $F = I_4$. This exact factorization is verified in Julia
by `HeisenbergLadderStaggeredField.ladder_rp`, and the unitary equivalence on every even ring is
proved in Lean 4 as `Leaderboard.Models.HeisenbergLadderStaggeredField.physicalSpectrum_eq`.

## Seeds and certified bounds

Each certificate combines the complete verified spectrum of the $4$-rung ring ($4^4 = 256$
states) with verified sparse Rayleigh–Ritz lower bounds on $Z_8(\beta_0)$ and $Z_8(2\beta_0)$
($4^8 = 65,536$ states, decomposed by translation, $\mathbb{Z}_2$ spin parity, leg exchange, and
lattice reflection; 24 Ritz levels in the $(q = 0, k = 0, +1)$ ground-state block and 12 in all
other blocks), with a $10^{-8}$ defect pad. All bounds below are rounded down.

| $J_\perp$ | $h$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Chain $\Delta_L >$ | Lean $\Delta_L >$ | $\Delta_8$ (Ritz) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/2$ | $3$ | $2$ | $0.0053186206$ | $0.0164033450$ | $1.604232$ | $1.602648$ | $1.604204$ | $4.1619$ |
| $1/2$ | $2$ | $9/4$ | $0.0157229064$ | $0.0492912090$ | $0.906538$ | $0.905835$ | $0.906514$ | $3.1156$ |
| $1/2$ | $3/2$ | $5/2$ | $0.0327006834$ | $0.0911597778$ | $0.515792$ | $0.515158$ | $0.515769$ | $2.5717$ |
| $1$ | $3$ | $7/4$ | $0.0039528038$ | $0.0187621664$ | $1.780639$ | $1.778829$ | $1.780607$ | $4.3594$ |
| $1$ | $2$ | $9/4$ | $0.0127411960$ | $0.0358151131$ | $1.054411$ | $1.053003$ | $1.054386$ | $3.2931$ |
| $1$ | $3/2$ | $9/4$ | $0.0233067311$ | $0.0781061887$ | $0.673425$ | $0.672721$ | $0.673400$ | $2.7339$ |
| $1$ | $1$ | $11/4$ | $0.0599295704$ | $0.1449005331$ | $0.196731$ | $0.196587$ | $0.196711$ | $2.1359$ |
| $2$ | $3$ | $7/4$ | $0.0030672101$ | $0.0104000777$ | $2.107739$ | $2.105929$ | $2.107707$ | $4.7967$ |
| $2$ | $2$ | $2$ | $0.0084163881$ | $0.0257809607$ | $1.368167$ | $1.366583$ | $1.368139$ | $3.7065$ |
| $2$ | $3/2$ | $2$ | $0.0149480981$ | $0.0547817404$ | $0.971106$ | $0.970314$ | $0.971078$ | $3.1317$ |
| $2$ | $1$ | $9/4$ | $0.0341242816$ | $0.1020371841$ | $0.512869$ | $0.512166$ | $0.512845$ | $2.5194$ |
| $2$ | $3/4$ | $5/2$ | $0.0580162644$ | $0.1469291640$ | $0.211992$ | $0.211834$ | $0.211970$ | $2.1917$ |

Lean 4 records live in `Leaderboard.Records.HeisenbergLadderStaggeredField` (`Jperp_1_2_h_3`
through `Jperp_2_h_3_4`).

## Reproduce

Run from the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`:

```sh
# Regenerate all 12 certificates and L = 8 partial Ritz spectra (~1 min 17 s, ~1.4 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/heisenberg_ladder_staggered_field/certify.jl

# Fast verification of exact RP, L = 4 spectra, stored L = 8 Ritz hashes, seeds, and bounds (~34 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/heisenberg_ladder_staggered_field/check.jl

# Full replay including fresh L = 8 sparse Rayleigh-Ritz solves (~57 s, ~1.4 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/heisenberg_ladder_staggered_field/check.jl --full

# Unit and regression tests (26/26 pass, ~25 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/heisenberg_ladder_staggered_field/test/runtests.jl
```

## What is rigorous

- **Exact algebra:** exact reflection positivity (`ladder_rp`) is verified in exact rational
  arithmetic; the checkerboard sublattice rotation uniting the rotated model and the physical
  staggered-field ladder on every even ring is proved in Lean 4 (`physicalSpectrum_eq`).
- **Spectral enclosures:** $L = 4$ complete spectra use `CertifiedGaps.VerifiedSpectra` (exact
  block assembly, IEEE binary64 + BLAS residual/orthogonality verification with a priori
  $\gamma_n$ rounding bounds, Weyl/polar-factor enclosures, and interval $\log Z$ summation).
  $L = 8$ partition-function lower bounds use `CertifiedGaps.RitzBounds` (verified Rayleigh–Ritz
  eigenvalue upper bounds across all 20 symmetry blocks, combined via the exact coupling
  identity).
- **Doubling recurrence and physical-frame Lean 4 proofs:** the rational chain and interval
  bounds use `CertifiedGaps.Recurrence` and `IntervalArithmetic`;
  `Leaderboard.Models.HeisenbergLadderStaggeredField`, `Chains.HeisenbergLadderStaggeredField`,
  and `Records.HeisenbergLadderStaggeredField` prove every seeded theorem directly for
  `physicalSpectrum Jperp h` using only standard axioms (`propext`, `Classical.choice`,
  `Quot.sound`).
- **Floating-point diagnostics:** `scripts/scan.jl` is a diagnostic script not used in the
  certificate chain.

## Layout

- `IDEAS.md`: route analysis memo and outcome summary.
- `README.md`: this summary.
- `src/HeisenbergLadderStaggeredField.jl`: rotated `RingModel`, exact RP data, and 12-point
  driver.
- `certify.jl`: generates `results/certificate_J*_h*_n4.json`, `results/partial_J*_h*_L8.json`,
  and `results/summary.json`.
- `check.jl`: verifies all 12 certificates (`--full` replays fresh $L = 8$ sparse Ritz solves).
- `scripts/scan.jl`: diagnostic scan script.
- `test/runtests.jl`: unit tests for exact RP, physical vs rotated spectrum matching at
  $L = 2, 4$, large-$h$ Néel asymptotics, and verified $L = 4$ dimensions.
- `results/`: symlink to `../../../data/models/heisenberg_ladder_staggered_field/`, holding all
  12 certificates, partial spectra, and `summary.json`.
