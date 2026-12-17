# Spin-1 bilinear–biquadratic chain with single-ion anisotropy

Uniform spectral-gap certificates and companion Cartesian-basis Lean 4 seeded theorems for the
periodic spin-1 bilinear–biquadratic (BLBQ) chain with uniaxial single-ion anisotropy $D > 0$
across all three BLBQ regimes: Haldane ($\lambda = 1/4, 1/2$), Takhtajan–Babujian critical
coupling ($\lambda = 1$), and dimerized ($\lambda = 2$). All 16 parameter points use coupled
half-length $n_0 = 6$ Rayleigh–Ritz seeds (complete verified 6-site spectrum plus rigorous
12-site Ritz bounds across all 28 real symmetry blocks) and cover every even ring length
$L \ge 6$ sites.

| $(\lambda, D)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/4, 6)$ | $(6, 11/8)$ | `1.796178` | even $L \ge 6$ sites |
| $(1/4, 5)$ | $(6, 25/16)$ | `1.035919` | even $L \ge 6$ sites |
| $(1/4, 9/2)$ | $(6, 27/16)$ | `0.636309` | even $L \ge 6$ sites |
| $(1/4, 4)$ | $(6, 31/16)$ | `0.122787` | even $L \ge 6$ sites |
| $(1/2, 6)$ | $(6, 19/16)$ | `1.842899` | even $L \ge 6$ sites |
| $(1/2, 5)$ | $(6, 21/16)$ | `1.052321` | even $L \ge 6$ sites |
| $(1/2, 9/2)$ | $(6, 23/16)$ | `0.621023` | even $L \ge 6$ sites |
| $(1/2, 17/4)$ | $(6, 3/2)$ | `0.367764` | even $L \ge 6$ sites |
| $(1, 7)$ | $(6, 7/8)$ | `2.640978` | even $L \ge 6$ sites |
| $(1, 6)$ | $(6, 15/16)$ | `1.827322` | even $L \ge 6$ sites |
| $(1, 5)$ | $(6, 17/16)$ | `0.940862` | even $L \ge 6$ sites |
| $(1, 9/2)$ | $(6, 9/8)$ | `0.376825` | even $L \ge 6$ sites |
| $(2, 8)$ | $(6, 5/8)$ | `3.218778` | even $L \ge 6$ sites |
| $(2, 7)$ | $(6, 5/8)$ | `2.286914` | even $L \ge 6$ sites |
| $(2, 6)$ | $(6, 11/16)$ | `1.265617` | even $L \ge 6$ sites |
| $(2, 11/2)$ | $(6, 3/4)$ | `0.593715` | even $L \ge 6$ sites |

## Model

The periodic spin-1 bilinear–biquadratic chain with single-ion anisotropy on a ring of $L$ sites
(local dimension $d = 3$) has Hamiltonian

```math
H_L = \sum_{j=1}^L \Bigl[
  \mathbf{S}_j \cdot \mathbf{S}_{j+1}
  - \lambda\, (\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2
\Bigr] + D \sum_{j=1}^L (S_j^z)^2, \qquad \lambda \ge 0,\ D > 0.
```

Ring lengths $L$ count spin-1 sites. At $\lambda = 0$ this reduces to `spin1_largeD`; at $D = 0$
it is the spin-1 BLBQ chain ($\tan\theta = -\lambda$), covering the Haldane phase
($0 < \lambda < 1$), the integrable Takhtajan–Babujian critical point ($\lambda = 1$,
$\theta = -\pi/4$), and the spontaneously dimerized phase ($\lambda > 1$).

In the Cartesian basis $|x\rangle, |y\rangle, |z\rangle$, the Hamiltonian conserves $\mathbb{Z}_2$
parity (`charge = [1, 1, 0]` mod 2), the on-site involution `SWAP_XY` ($|x\rangle \leftrightarrow |y\rangle$),
translations, and trivial lattice reflection $I_3$, decomposing the 12-site ($3^{12} = 531{,}441$-state)
ring into 28 real symmetric blocks of maximum dimension $\le 11{,}200$.

## Reflection positivity

In the unrotated Cartesian spin-1 basis (zero frame change, zero constant shift, trivial internal
reflection $F = I_3$), the real antisymmetric spin generators $G_\alpha = i S^\alpha$
($(G_\alpha)_{ab} = -\varepsilon_{\alpha ab}$) satisfy
$-\mathbf{S}_1 \cdot \mathbf{S}_2 = \sum_\alpha G_\alpha \otimes G_\alpha = K - \mathrm{SWAP}_9$
and $(\mathbf{S}_1 \cdot \mathbf{S}_2)^2 = I_9 + K$, where $K = \sum_{a,b} |a,a\rangle\langle b,b|$.
Decomposing $K = \sum_a E_{aa} \otimes E_{aa} + \frac{1}{2}\sum_{a<b} S_{ab} \otimes S_{ab} + \frac{1}{2}\sum_\alpha G_\alpha \otimes G_\alpha$
($S_{ab} = E_{ab} + E_{ba}$) gives the exact 10-factor rational reflection-positivity identity

```math
-h = \Bigl(1 + \frac{\lambda}{2}\Bigr) \sum_{\alpha=1}^3 G_\alpha \otimes G_\alpha
     + \lambda\, I_3 \otimes I_3
     + \lambda \sum_{a=1}^3 E_{aa} \otimes E_{aa}
     + \frac{\lambda}{2} \sum_{1 \le a < b \le 3} S_{ab} \otimes S_{ab},
```

with nonnegative rational weights for all $\lambda \ge 0$ and real symmetric diagonal on-site term
$o = D\,(S^z)^2 = D\,\mathrm{diag}(1, 1, 0)$. This identity is verified in exact `Rational{BigInt}`
arithmetic by `blbq_largeD_rp` (`src/SpinOneBLBQLargeD.jl`), checked on every run of `check.jl`,
and proved in Lean 4 in `code/leaderboard/Leaderboard/Models/SpinOneBLBQLargeD.lean` (`oc_eq`,
`bondMatrix_eq`).

## Seeds and certified bounds

All 16 certificates use the exact coupling identity (`GapCertificates.coupled_seed_bounds`) at
$n_0 = 6$ with complete verified 6-site spectra (max eigenvalue radius $3.70 \times 10^{-11}$) and
rigorous 12-site Rayleigh–Ritz upper bounds (`RitzBounds.partial_ring_spectrum`, 12 lowest levels
per block across all 28 real blocks), with seed defects padded upward by $10^{-8}$. Every point
carries a companion 14-step Cartesian-basis Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.SpinOneBLBQLargeD`.

| $(\lambda, D)$ | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ upper bound | $\varepsilon_\tau$ upper bound | interval bound $\ge$ | Lean 4 bound $>$ | $\Delta_{12}$ (Ritz) |
|---|---|---:|---:|---:|---:|---:|
| $(1/4, 6)$ | $(6, 11/8)$ | `0.00986628` | `0.03359695` | `1.796178` | `1.796137` | `4.7317` |
| $(1/4, 5)$ | $(6, 25/16)$ | `0.02450091` | `0.07017457` | `1.035919` | `1.035883` | `3.7694` |
| $(1/4, 9/2)$ | $(6, 27/16)$ | `0.04037471` | `0.10599676` | `0.636309` | `0.636275` | `3.2929` |
| $(1/4, 4)$ | $(6, 31/16)$ | `0.07114337` | `0.16145738` | `0.122787` | `0.122758` | `2.8209` |
| $(1/2, 6)$ | $(6, 19/16)$ | `0.01288709` | `0.04350344` | `1.842899` | `1.842852` | `5.2760` |
| $(1/2, 5)$ | $(6, 21/16)$ | `0.02926395` | `0.08544080` | `1.052321` | `1.052278` | `4.3084` |
| $(1/2, 9/2)$ | $(6, 23/16)$ | `0.04672367` | `0.11943048` | `0.621023` | `0.620984` | `3.8270` |
| $(1/2, 17/4)$ | $(6, 3/2)$ | `0.05924100` | `0.14434734` | `0.367764` | `0.367727` | `3.5869` |
| $(1, 7)$ | $(6, 7/8)$ | `0.01079736` | `0.03921967` | `2.640978` | `2.640914` | `7.3090` |
| $(1, 6)$ | $(6, 15/16)$ | `0.02065492` | `0.06575093` | `1.827322` | `1.827262` | `6.3202` |
| $(1, 5)$ | $(6, 17/16)$ | `0.04345956` | `0.11116138` | `0.940862` | `0.940809` | `5.3260` |
| $(1, 9/2)$ | $(6, 9/8)$ | `0.06388699` | `0.15254363` | `0.376825` | `0.376775` | `4.8255` |
| $(2, 8)$ | $(6, 5/8)$ | `0.01646099` | `0.05037345` | `3.218778` | `3.218688` | `10.2948` |
| $(2, 7)$ | $(6, 5/8)$ | `0.02620221` | `0.08317636` | `2.286914` | `2.286825` | `9.2568` |
| $(2, 6)$ | $(6, 11/16)$ | `0.04673243` | `0.12156136` | `1.265617` | `1.265535` | `8.1983` |
| $(2, 11/2)$ | $(6, 3/4)$ | `0.06539201` | `0.14994272` | `0.593715` | `0.593641` | `7.6587` |

Exact rational seed defects $\varepsilon_{\mathrm{s}}$ and $\varepsilon_\tau$ are stored in each
`results/certificate_*.json` file.

## Reproduce

Run all commands from the repository root using the shared core environment (`code/julia`):

```sh
# Unit and regression tests (21.9 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/test/runtests.jl

# Fast certificate check: hashes, exact RP, fresh L=6 spectrum + stored L=12 Ritz (37.3 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/check.jl

# Full replay from scratch including all 12-site Rayleigh-Ritz bounds (5 m 55 s, peak RSS 1.41 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/check.jl --full

# Regenerate all 16 certificates and partial spectra from scratch (6 m 10 s, peak RSS 1.38 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/certify.jl
```

## What is rigorous

- **Exact reflection positivity:** verified in exact `Rational{BigInt}` arithmetic by
  `blbq_largeD_rp` (`src/SpinOneBLBQLargeD.jl`) and proved directly in the Cartesian basis in
  Lean 4 (`Leaderboard.Models.SpinOneBLBQLargeD`).
- **Seed spectra and coupled defect enclosures:** the 6-site spectrum is enclosed completely by
  `VerifiedSpectra.verified_ring_spectrum` (`verified_eigen`), and the lowest 12 levels of each of
  the 28 real 12-site blocks are rigorously bounded above by `RitzBounds.partial_ring_spectrum`
  (Courant–Fischer + Ostrowski/Weyl under the IEEE binary64 rounding model: round to nearest,
  gradual underflow, standard $\gamma_n$ dot-product bound valid for any BLAS summation order and
  FMA; Lanczos is never trusted). Partition-function enclosures and coupled seed defects are
  computed in outward-rounded interval arithmetic (`IntervalArithmetic`).
- **Doubling recurrence and gap bounds:** the 48-step interval bound is computed by
  `CertifiedGaps.certified_gap_bound` and re-verified by `check.jl`; the companion 14-step
  rational chains are checked inside the Lean 4 kernel (`decide +kernel`) in
  `Leaderboard.Chains.SpinOneBLBQLargeD` and `Leaderboard.Records.SpinOneBLBQLargeD`, depending
  only on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Diagnostics (not certificates):** `scripts/scan.jl` and the $\Delta_{12}$ Ritz gap estimate
  column above are diagnostics only.

## Layout

| Path | Content |
|---|---|
| `README.md` | Summary, conventions, certified bounds, and reproduction commands |
| `IDEAS.md` | Route analysis memo and outcome |
| `certify.jl` | Certificate and partial-spectrum generator for `POINTS` (hash-pinned) |
| `check.jl` | Standalone checker (`--full` replays all 12-site Ritz bounds; hash-pinned) |
| `src/SpinOneBLBQLargeD.jl` | Exact Cartesian `RingModel`, 10-factor RP certificate (hash-pinned) |
| `src/points.jl` | List of certified `(lambda, D, n0, β0)` points (outside `SOURCES`) |
| `scripts/scan.jl` | Coupled $n_0 = 6$ Ritz seed and 12-site gap diagnostic scan |
| `test/runtests.jl` | Unit tests for exact RP, block completeness, and $S^z$-basis match |
| `results/` | Relative symlink to `../../../data/models/blbq_largeD/` holding certificates and Ritz files |
