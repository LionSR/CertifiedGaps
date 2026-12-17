# Two-leg spin-1/2 XXZ ladder

Certified uniform spectral gaps for the periodic two-leg spin-1/2 XXZ ladder across both the
easy-plane ($\Delta = 0$ XY ladder, $\Delta = 1/2$) and easy-axis ($\Delta = 2, 3$) anisotropy
regimes, using complete verified $n_0 = 4$ rung spectra ($L = 4, 8$ rungs = $8, 16$ spins). For each point, Lean 4 proves the gap bootstrap for the physical XXZ ladder conditional on the finite seeds certified in Julia. The bounds cover every even ring of $L \ge 4$ rungs ($N = 2L \ge 8$ spins).

| $(\Delta, J_\perp)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(0, 8)$ | $(4, 2)$ | $1.346556$ | even $L \ge 4$ rungs |
| $(0, 6)$ | $(4, 5/2)$ | $0.688512$ | even $L \ge 4$ rungs |
| $(0, 5)$ | $(4, 3)$ | $0.361494$ | even $L \ge 4$ rungs |
| $(0, 17/4)$ | $(4, 15/4)$ | $0.078929$ | even $L \ge 4$ rungs |
| $(1/2, 5)$ | $(4, 17/8)$ | $1.147959$ | even $L \ge 4$ rungs |
| $(1/2, 4)$ | $(4, 5/2)$ | $0.650948$ | even $L \ge 4$ rungs |
| $(1/2, 7/2)$ | $(4, 23/8)$ | $0.398491$ | even $L \ge 4$ rungs |
| $(1/2, 3)$ | $(4, 27/8)$ | $0.115510$ | even $L \ge 4$ rungs |
| $(2, 6)$ | $(4, 5/4)$ | $1.841261$ | even $L \ge 4$ rungs |
| $(2, 5)$ | $(4, 11/8)$ | $1.121544$ | even $L \ge 4$ rungs |
| $(2, 4)$ | $(4, 15/8)$ | $0.382377$ | even $L \ge 4$ rungs |
| $(2, 15/4)$ | $(4, 2)$ | $0.151626$ | even $L \ge 4$ rungs |
| $(3, 8)$ | $(4, 7/8)$ | $2.060915$ | even $L \ge 4$ rungs |
| $(3, 7)$ | $(4, 1)$ | $1.341998$ | even $L \ge 4$ rungs |
| $(3, 6)$ | $(4, 5/4)$ | $0.596766$ | even $L \ge 4$ rungs |
| $(3, 11/2)$ | $(4, 3/2)$ | $0.107200$ | even $L \ge 4$ rungs |

## Model

The Hamiltonian on a periodic ring of $L$ two-spin rungs ($N = 2L$ spin-½ sites, cell dimension
$d = 4$, legs $a \in \{1, 2\}$) is

```math
H_L = \sum_{j=1}^L \sum_{a=1}^2
  \big(S_{a,j}^x S_{a,j+1}^x + S_{a,j}^y S_{a,j+1}^y + \Delta\, S_{a,j}^z S_{a,j+1}^z\big)
  + J_\perp \sum_{j=1}^L
  \big(S_{1,j}^x S_{2,j}^x + S_{1,j}^y S_{2,j}^y + \Delta\, S_{1,j}^z S_{2,j}^z\big),
```

with $\Delta \ge 0$, $J_\perp > 0$, and periodic boundary conditions $L + 1 \equiv 1$. Ring
lengths $L$ and the seed length $n_0$ count two-spin rungs ($N = 2L$ spins). This family
generalizes `code/models/heisenberg_ladder/` ($\Delta = 1$) across both the easy-plane
($\Delta = 0, 1/2$) and easy-axis ($\Delta = 2, 3$) regimes.

## Reflection positivity

In the leg-rotated frame $U = \bigotimes_{j=1}^L (I_2 \otimes 2i S^y)$ (uniform $\pi$ rotation
around the $y$-axis on every leg-2 spin, preserving total $S^z$, leg exchange, and lattice
reflection), the leg bond is unchanged and the on-site rung term becomes real symmetric:

```math
o = -J_\perp (X \otimes X + A \otimes A + \Delta\, Z \otimes Z),
```

with real spin matrices $X = S^x$, $A = i S^y$, and $Z = S^z$. With the real symmetric involution
$F = \sigma^y \otimes \sigma^y = -4 A \otimes A$ as the internal cell reflection,

```math
-h_{\mathrm{leg}} = \sum_{a=1}^2
  \big(X_a \otimes F X_a F + A_a \otimes F A_a F + \Delta\, Z_a \otimes F Z_a F\big),
\qquad F o F = o,
```

with nonnegative rational weights $(1, 1, \Delta, 1, 1, \Delta)$ for every $\Delta \ge 0$ (at
$\Delta = 0$, the $Z_a$ factors drop out with four unit-weight factors). This exact identity and
the frame equivalence are verified in Julia by `XXZLadder.ladder_rp` and `XXZLadder.check_frame`
inside `certify.jl` and `check.jl`. In Lean 4, `Leaderboard.Models.XXZLadder` formalizes the
checkerboard-rotated `RPRing` model and proves `physicalSpectrum_eq` showing that the physical
XXZ ladder has the exact same spectrum on every even ring of $L$ rungs for every $\Delta \ge 0$.

## Seeds and certified bounds

Every certificate uses the complete verified spectra of the $4$-rung ($d^4 = 256$) and $8$-rung
($d^8 = 65,536$, 91 real symmetry blocks, largest block dimension $715$) rings via
`GapCertificates.certify_point`, with no coupling penalty. All bounds below are rounded down.

| $\Delta$ | $J_\perp$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Chain $\Delta_L >$ | Lean $\Delta_L >$ | $\Delta_8$ (ED) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $8$ | $2$ | $0.0188235005$ | $0.0193722522$ | $1.346556$ | $1.344972$ | $1.346528$ | $3.0657$ |
| $0$ | $6$ | $5/2$ | $0.0524697346$ | $0.0397611367$ | $0.688512$ | $0.687878$ | $0.688489$ | $2.0887$ |
| $0$ | $5$ | $3$ | $0.0996810898$ | $0.0509946751$ | $0.361494$ | $0.361230$ | $0.361476$ | $1.6076$ |
| $0$ | $17/4$ | $15/4$ | $0.1769071098$ | $0.0492576134$ | $0.078929$ | $0.078823$ | $0.078914$ | $1.2531$ |
| $1/2$ | $5$ | $17/8$ | $0.0275272453$ | $0.0206507415$ | $1.147959$ | $1.146469$ | $1.147933$ | $2.8367$ |
| $1/2$ | $4$ | $5/2$ | $0.0612483855$ | $0.0377156883$ | $0.650948$ | $0.650315$ | $0.650926$ | $2.1103$ |
| $1/2$ | $7/2$ | $23/8$ | $0.0997643111$ | $0.0424023367$ | $0.398491$ | $0.398214$ | $0.398471$ | $1.7525$ |
| $1/2$ | $3$ | $27/8$ | $0.1688946232$ | $0.0503119370$ | $0.115510$ | $0.115393$ | $0.115493$ | $1.4011$ |
| $2$ | $6$ | $5/4$ | $0.0313799975$ | $0.0233748803$ | $1.841261$ | $1.839717$ | $1.841216$ | $4.0610$ |
| $2$ | $5$ | $11/8$ | $0.0587700118$ | $0.0489409290$ | $1.121544$ | $1.120392$ | $1.121503$ | $3.0746$ |
| $2$ | $4$ | $15/8$ | $0.1371851339$ | $0.0511908959$ | $0.382377$ | $0.381955$ | $0.382348$ | $2.0970$ |
| $2$ | $15/4$ | $2$ | $0.1692514272$ | $0.0602308239$ | $0.151626$ | $0.151428$ | $0.151598$ | $1.8553$ |
| $3$ | $8$ | $7/8$ | $0.0441499236$ | $0.0422383901$ | $2.060915$ | $2.059105$ | $2.060851$ | $5.0342$ |
| $3$ | $7$ | $1$ | $0.0723612056$ | $0.0539672647$ | $1.341998$ | $1.340415$ | $1.341942$ | $4.0402$ |
| $3$ | $6$ | $5/4$ | $0.1300485947$ | $0.0572745020$ | $0.596766$ | $0.596132$ | $0.596721$ | $3.0498$ |
| $3$ | $11/2$ | $3/2$ | $0.1845502710$ | $0.0503525930$ | $0.107200$ | $0.107068$ | $0.107163$ | $2.5576$ |

Lean 4 records live in `Leaderboard.Records.XXZLadder` (`Delta_0_Jperp_8` through
`Delta_3_Jperp_11_2`).

## Reproduce

Run from the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`:

```sh
# Regenerate all 16 certificates (~2 min 42 s, ~1.3 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xxz_ladder/certify.jl

# Fast verification of exact RP, frame equivalence, hashes, seeds, and bounds (~29 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xxz_ladder/check.jl

# Full replay including all L = 4 and L = 8 block eigensolves (~2 min 21 s, ~1.3 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xxz_ladder/check.jl --full

# Unit and regression tests (51/51 pass, ~30 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xxz_ladder/test/runtests.jl
```

## What is rigorous

- **Exact algebra:** the leg-2 rotation frame equivalence (`check_frame`) and reflected
  reflection-positivity identity (`ladder_rp`) are checked in exact rational arithmetic.
- **Complete spectral enclosures:** $L = 4$ and $L = 8$ spectra are enclosed by
  `CertifiedGaps.VerifiedSpectra` (exact rational symmetry-block assembly, IEEE binary64 + BLAS
  residual and orthogonality verification with a priori $\gamma_n$ rounding bounds,
  Weyl/polar-factor perturbation enclosures, and interval $\log Z$ summation).
- **Doubling recurrence and physical-frame Lean 4 proofs:** the rational chain and interval
  bounds use `CertifiedGaps.Recurrence` and `IntervalArithmetic`; `Leaderboard.Models.XXZLadder`,
  `Leaderboard.Chains.XXZLadder`, and `Leaderboard.Records.XXZLadder` prove every seeded gap
  theorem directly for `physicalSpectrum Δ Jperp` using only the standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostics:** `scripts/scan.jl` is floating-point only and is not part of the
  certificate chain.

## Layout

- `IDEAS.md`: route analysis memo and outcome summary.
- `README.md`: this summary.
- `src/XXZLadder.jl`: physical and leg-rotated `RingModel`, exact RP data, frame check, and
  16-point driver.
- `certify.jl`: generates `results/certificate_D*_J*_n4.json` and `results/summary.json`.
- `check.jl`: verifies all 16 certificates (`--full` replays all $L = 4, 8$ verified spectra).
- `scripts/scan.jl`: diagnostic floating-point scan.
- `test/runtests.jl`: unit tests for frame change, exact RP, spectrum matching, strong-rung
  asymptotics, and verified $L = 4$ dimensions.
- `results/`: symlink to `../../../data/models/xxz_ladder/`, holding all 16 certificates and
  `summary.json`.
