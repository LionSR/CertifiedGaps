# Two-leg spin-1/2 XYZ ladder

Uniform spectral-gap certificates and companion Lean 4 seeded theorems for the periodic two-leg
antiferromagnetic spin-1/2 XYZ ladder at leg couplings $(J_x, J_y) = (1, 1/2)$ across three
anisotropy regimes ($J_z \in \{0, 1/4, 3/2\}$). All 15 parameter points use complete verified
spectra at seed length $n_0 = 4$ rungs ($L = 4, 8$; 8 and 16 spins) and cover every even ring
length $L \ge 4$ rungs ($N \ge 8$ spins, $4 \mid N$).

| $(J_z, J_\perp)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(0, 4)$ | $(4, 9/4)$ | `1.491297` | even $L \ge 4$ rungs |
| $(0, 7/2)$ | $(4, 19/8)$ | `1.166362` | even $L \ge 4$ rungs |
| $(0, 3)$ | $(4, 11/4)$ | `0.841916` | even $L \ge 4$ rungs |
| $(0, 5/2)$ | $(4, 25/8)$ | `0.519389` | even $L \ge 4$ rungs |
| $(0, 2)$ | $(4, 4)$ | `0.182492` | even $L \ge 4$ rungs |
| $(0, 15/8)$ | $(4, 35/8)$ | `0.078561` | even $L \ge 4$ rungs |
| $(1/4, 4)$ | $(4, 9/4)$ | `1.478836` | even $L \ge 4$ rungs |
| $(1/4, 7/2)$ | $(4, 19/8)$ | `1.155873` | even $L \ge 4$ rungs |
| $(1/4, 3)$ | $(4, 11/4)$ | `0.829710` | even $L \ge 4$ rungs |
| $(1/4, 5/2)$ | $(4, 25/8)$ | `0.507690` | even $L \ge 4$ rungs |
| $(1/4, 2)$ | $(4, 31/8)$ | `0.167249` | even $L \ge 4$ rungs |
| $(1/4, 15/8)$ | $(4, 35/8)$ | `0.053736` | even $L \ge 4$ rungs |
| $(3/2, 4)$ | $(4, 2)$ | `0.859680` | even $L \ge 4$ rungs |
| $(3/2, 7/2)$ | $(4, 9/4)$ | `0.534774` | even $L \ge 4$ rungs |
| $(3/2, 3)$ | $(4, 21/8)$ | `0.175857` | even $L \ge 4$ rungs |

## Model

The two-leg antiferromagnetic spin-1/2 XYZ ladder on a periodic ring of $L$ two-spin rungs
($N = 2L$ spins, local cell dimension $d = 4$) has Hamiltonian

```math
H_L = \sum_{j=1}^L \left[ \sum_{\ell=1}^2 \bigl(
  J_x S_{\ell,j}^x S_{\ell,j+1}^x
  + J_y S_{\ell,j}^y S_{\ell,j+1}^y
  + J_z S_{\ell,j}^z S_{\ell,j+1}^z
\bigr) + J_\perp\, \mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j} \right],
```

with standard spin-1/2 operators $S^\alpha = \frac{1}{2}\sigma^\alpha$. Ring lengths $L$ count
two-spin rungs (unit cells), so an $L$-rung ring contains $N = 2L$ spins. The certified family
fixes $(J_x, J_y) = (1, 1/2)$ and varies $J_z \in \{0, 1/4, 3/2\}$ (planar asymmetric XY legs,
easy-plane XYZ, and easy-axis XYZ) together with antiferromagnetic rung exchange $J_\perp > 0$.

Although $J_x \neq J_y$ breaks continuous $U(1)$ spin conservation, the Hamiltonian commutes with
the $\mathbb{Z}_2$ spin-parity charge ($n_\uparrow \bmod 2$), global spin flip $X \otimes X$, leg
exchange $\mathrm{SWAP}$, rung translations, and trivial lattice reflection $I_4$. At $L = 8$
rungs ($4^8 = 65{,}536$ states), these symmetries decompose $H_8$ into 40 real symmetric blocks of
maximum dimension 1,078.

## Reflection positivity

In the unrotated physical $S^z$ basis (no basis or frame change), let
$R = 2i S^y = \bigl(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\bigr)$ and define the
real symmetric rung involution $F = R \otimes R$ ($F^\top = F$, $F^2 = I_4$). Conjugation by $F$
leaves the on-site rung exchange invariant ($F o F = o$) and maps $S_\ell^x \mapsto -S_\ell^x$,
$i S_\ell^y \mapsto +(i S_\ell^y)$, and $S_\ell^z \mapsto -S_\ell^z$ on each leg $\ell \in \{1, 2\}$.
Hence, for every $J_x, J_y, J_z \ge 0$ and every $J_\perp \in \mathbb{R}$, the bond interaction
satisfies the exact rational reflected reflection-positivity identity

```math
-h = \sum_{\ell=1}^2 \left[
  J_x\, S_\ell^x \otimes (F S_\ell^x F)
  + J_y\, (i S_\ell^y) \otimes (F (i S_\ell^y) F)
  + J_z\, S_\ell^z \otimes (F S_\ell^z F)
\right]
```

with real symmetric on-site term $o = J_\perp\, \mathbf{S}_1 \cdot \mathbf{S}_2$. This identity is
verified exactly in `Rational{BigInt}` arithmetic by `xyz_ladder_rp` in `src/XYZLadder.jl`, checked
for every stored certificate by `check.jl`, and proved in Lean 4 in
`code/leaderboard/Leaderboard/Models/XYZLadder.lean` (`oc_eq` and `bondMatrix_eq`).

## Seeds and certified bounds

All 15 certificates use complete verified spectra of the 4-rung and 8-rung rings ($n_0 = 4$), with
maximum verified eigenvalue enclosure radius $7.35 \times 10^{-9}$. Every point also has a companion
14-step Lean 4 `Record.Seeded` theorem in `Leaderboard.Records.XYZLadder` stated directly for the
physical-basis spectrum.

| $(J_z, J_\perp)$ | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ upper bound | $\varepsilon_\tau$ upper bound | interval bound $\ge$ | Lean 4 bound $>$ | $\Delta_{8\text{-rung}}$ (ED) |
|---|---|---:|---:|---:|---:|---:|
| $(0, 4)$ | $(4, 9/4)$ | `0.011481169` | `0.008544305` | `1.491297` | `1.491272` | `3.0163` |
| $(0, 7/2)$ | $(4, 19/8)$ | `0.018070179` | `0.017409456` | `1.166362` | `1.166338` | `2.5188` |
| $(0, 3)$ | $(4, 11/4)$ | `0.032456369` | `0.021290330` | `0.841916` | `0.841895` | `2.0220` |
| $(0, 5/2)$ | $(4, 25/8)$ | `0.061494607` | `0.037822873` | `0.519389` | `0.519372` | `1.5268` |
| $(0, 2)$ | $(4, 4)$ | `0.136845482` | `0.049697067` | `0.182492` | `0.182478` | `1.0346` |
| $(0, 15/8)$ | $(4, 35/8)$ | `0.171847421` | `0.051553343` | `0.078561` | `0.078549` | `0.9125` |
| $(1/4, 4)$ | $(4, 9/4)$ | `0.011991260` | `0.008551272` | `1.478836` | `1.478812` | `3.0216` |
| $(1/4, 7/2)$ | $(4, 19/8)$ | `0.018936831` | `0.017369264` | `1.155873` | `1.155850` | `2.5250` |
| $(1/4, 3)$ | $(4, 11/4)$ | `0.034152722` | `0.021111263` | `0.829710` | `0.829690` | `2.0297` |
| $(1/4, 5/2)$ | $(4, 25/8)$ | `0.064895704` | `0.037098153` | `0.507690` | `0.507672` | `1.5367` |
| $(1/4, 2)$ | $(4, 31/8)$ | `0.141173423` | `0.055675133` | `0.167249` | `0.167234` | `1.0481` |
| $(1/4, 15/8)$ | $(4, 35/8)$ | `0.181430191` | `0.048635080` | `0.053736` | `0.053723` | `0.9274` |
| $(3/2, 4)$ | $(4, 2)$ | `0.060323800` | `0.029906086` | `0.859680` | `0.859652` | `2.5902` |
| $(3/2, 7/2)$ | $(4, 9/4)$ | `0.096716404` | `0.038835630` | `0.534774` | `0.534749` | `2.1050` |
| $(3/2, 3)$ | $(4, 21/8)$ | `0.163307305` | `0.049277286` | `0.175857` | `0.175836` | `1.6257` |

Exact rational seed defects $\varepsilon_{\mathrm{s}}$ and $\varepsilon_\tau$ are stored in each
`results/certificate_*.json` file.

## Reproduce

Run all commands from the repository root using the shared core environment (`code/julia`):

```sh
# Unit and regression tests (25.4 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_ladder/test/runtests.jl

# Fast certificate check: source hashes, exact RP, rational chains, interval bounds (24.9 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_ladder/check.jl

# Full spectral replay from scratch for all 15 points (8 m 50 s, peak RSS 1.28 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_ladder/check.jl --full

# Regenerate all 15 certificates from scratch (9 m 08 s, peak RSS 1.30 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_ladder/certify.jl
```

## What is rigorous

- **Exact reflection positivity:** verified in exact `Rational{BigInt}` arithmetic by
  `xyz_ladder_rp` (`src/XYZLadder.jl`) and proved in Lean 4 (`Leaderboard.Models.XYZLadder`).
- **Seed spectra and defect enclosures:** computed by `CertifiedGaps.VerifiedSpectra` and
  `CertifiedGaps.GapCertificates.certify_point`. Every symmetry block is built exactly, its
  eigenpairs are enclosed via `verified_eigen` under the IEEE binary64 rounding model (round to
  nearest, gradual underflow, standard $\gamma_n$ dot-product bound valid for any BLAS summation
  order and FMA) with Weyl/Ostrowski/polar-factor perturbation bounds, and $\log Z_L(\beta)$ and
  the seed defects $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ are accumulated in outward-rounded
  interval arithmetic (`IntervalArithmetic`).
- **Doubling recurrence and gap bounds:** the 48-step interval bound is computed by
  `CertifiedGaps.certified_gap_bound` and re-verified by `check.jl`; the companion 14-step rational
  chains are checked inside the Lean 4 kernel (`decide +kernel`) in
  `Leaderboard.Chains.XYZLadder` and `Leaderboard.Records.XYZLadder`, depending only on Lean's
  standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Diagnostics (not certificates):** `scripts/scan.jl` and the $\Delta_{8\text{-rung}}$ ED column
  above are floating-point diagnostics only.

## Layout

| Path | Content |
|---|---|
| `README.md` | Summary, conventions, certified bounds, and reproduction commands |
| `IDEAS.md` | Route analysis memo and outcome |
| `certify.jl` | Certificate generator for `POINTS` (hash-pinned in certificates) |
| `check.jl` | Standalone checker (`--full` replays all 4- and 8-rung spectra; hash-pinned) |
| `src/XYZLadder.jl` | Exact rational `RingModel` and reflected RP certificate (hash-pinned) |
| `src/points.jl` | List of certified `(Jz, Jperp, n0, β0)` points (outside `SOURCES`) |
| `scripts/scan.jl` | Floating-point $n_0 = 4$ seed and 8-rung gap diagnostic scan |
| `test/runtests.jl` | Unit tests for exact RP, block completeness, and independent Hamiltonian match |
| `results/` | Relative symlink to `../../../data/models/xyz_ladder/` holding the 15 JSON certificates |
