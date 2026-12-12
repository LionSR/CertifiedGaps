# Dimerized spin-1/2 XXZ chain

We certify uniform spectral gaps and unique ground states for the periodic dimerized spin-1/2 XXZ
chain at 12 genuinely interacting parameter points spanning easy-plane ($\Delta = 1/2$) and
easy-axis ($\Delta = 2, 3$) anisotropies across dimerizations $\delta \in \{4/5, 3/5, 1/2, 2/5,
3/10\}$. Every certificate uses complete verified spectra at $n_0 = 4$ two-spin cells ($L = 4, 8$
cells, i.e. $8$ and $16$ spins) through `CertifiedGaps.GapCertificates.certify_point`, proving a
uniform gap for every even $L \ge 4$ cells ($N = 2L \ge 8$ spins, $4 \mid N$). Every point also
carries a companion 14-step Lean 4 theorem in `Leaderboard.Records.DimerizedXXZ` stated directly
for the physical dimerized XXZ spectrum (`physicalSpectrum`). Decimal bounds below are rounded
**down**; exact rationals are stored in `results/`.

| parameter $(\Delta, \delta)$ | seed $(n_0 \text{ cells}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/2,\ 4/5)$ | $(4, 17/2)$ | $0.801244$ | every even $L \ge 4$ cells |
| $(1/2,\ 3/5)$ | $(4, 15/2)$ | $0.511328$ | every even $L \ge 4$ cells |
| $(1/2,\ 1/2)$ | $(4, 15/2)$ | $0.373237$ | every even $L \ge 4$ cells |
| $(1/2,\ 2/5)$ | $(4, 31/4)$ | $0.233523$ | every even $L \ge 4$ cells |
| $(1/2,\ 3/10)$ | $(4, 17/2)$ | $0.080851$ | every even $L \ge 4$ cells |
| $(2,\ 4/5)$ | $(4, 23/4)$ | $1.072772$ | every even $L \ge 4$ cells |
| $(2,\ 3/5)$ | $(4, 5)$ | $0.635362$ | every even $L \ge 4$ cells |
| $(2,\ 1/2)$ | $(4, 5)$ | $0.422312$ | every even $L \ge 4$ cells |
| $(2,\ 2/5)$ | $(4, 21/4)$ | $0.202833$ | every even $L \ge 4$ cells |
| $(3,\ 4/5)$ | $(4, 5)$ | $0.938844$ | every even $L \ge 4$ cells |
| $(3,\ 3/5)$ | $(4, 9/2)$ | $0.400016$ | every even $L \ge 4$ cells |
| $(3,\ 1/2)$ | $(4, 21/4)$ | $0.122302$ | every even $L \ge 4$ cells |

## Model

On a periodic ring of $L$ strong two-spin cells ($N = 2L$ spin-1/2 sites, so $L$ and $n_0$ count
two-spin cells, matching `code/models/dimerized_heisenberg/`),

```math
H_L = \sum_{j=1}^{2L} \left[1 + (-1)^j \delta\right]
  \left(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\right),
\qquad \Delta \ge 0,\quad \delta \in (0, 1).
```

Each unit cell ($d = 4$) contains one strong intra-cell bond of weight $1 + \delta$, and adjacent
cells are joined by a weak inter-cell bond of weight $1 - \delta$. Rotating the second spin of
every cell by the exact unitary $R = 2i S^y = e^{i\pi S^y}$ (`U_CELL = I ⊗ R`) maps every XXZ
bond to $-(S^x \otimes S^x + (iS^y) \otimes (iS^y) + \Delta\, S^z \otimes S^z)$. The rotated-frame
`RingModel` (`rotated_model` in `src/DimerizedXXZ.jl`) conserves the physical $U(1)$ charge
$q = S_1^z - S_2^z$ (`charge = [0, 1, -1, 0]`, `modulus = 0`), spin flip `flip = X ⊗ X`, and
lattice reflection `reflection = (X ⊗ X) * cellSwap`, splitting the $4^8 = 65{,}536$ states of the
8-cell (16-spin) ring into real symmetric blocks of dimension at most $480$. Exact equivalence to
`physical_model` is verified by `is_frame_change` in `certify.jl`, `check.jl`, and `test/runtests.jl`,
and formally proved in Lean 4 (`Leaderboard.Models.DimerizedXXZ.physicalSpectrum_eq`).

## Reflection positivity

In the rotated two-spin cell frame, with internal cell reflection $F = \mathrm{cellSwap}$ (real
symmetric involution commuting with $o_{\mathrm{rot}}$) and real spin-1/2 factors
$P = (S^x, iS^y, S^z)$,

```math
-h_{\mathrm{rot}} = (1 - \delta) \sum_{\alpha=1}^3 w_\alpha\, (I \otimes P_\alpha) \otimes F (I \otimes P_\alpha) F,
\qquad o_{\mathrm{rot}} = -(1 + \delta) \sum_{\alpha=1}^3 w_\alpha\, (P_\alpha \otimes P_\alpha),
```

with weights $w = (1, 1, \Delta) \ge 0$ for all $\Delta \ge 0$ and $\delta < 1$. `rotated_rp`
verifies this identity over `Rational{BigInt}` via `CertifiedGaps.RingModels.rp_certificate` and
`verify_rp` in `certify.jl`, `check.jl`, and `test/runtests.jl`.

## Seeds and certified bounds

All 12 points use complete verified spectra at $n_0 = 4$ cells ($L = 4$ and $L = 8$ cells, i.e. 8
and 16 spins). Every 8-cell eigenvalue enclosure radius is at most $7.80 \times 10^{-9}$.

| $\Delta$ | $\delta$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | gap $\ge$ (interval) | gap $>$ (chain) | gap $>$ (Lean 4) | $\Delta_{8\text{-cell}}$ (ED) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $1/2$ | $4/5$ | $17/2$ | $2.43358 \times 10^{-4}$ | $4.01157 \times 10^{-4}$ | $0.801244$ | $0.800498$ | $0.801237$ | $1.2460$ |
| $1/2$ | $3/5$ | $15/2$ | $5.66950 \times 10^{-3}$ | $6.92494 \times 10^{-3}$ | $0.511328$ | $0.510906$ | $0.511321$ | $0.9819$ |
| $1/2$ | $1/2$ | $15/2$ | $1.82619 \times 10^{-2}$ | $1.61957 \times 10^{-2}$ | $0.373237$ | $0.372814$ | $0.373229$ | $0.8448$ |
| $1/2$ | $2/5$ | $31/4$ | $5.20382 \times 10^{-2}$ | $3.25967 \times 10^{-2}$ | $0.233523$ | $0.233318$ | $0.233515$ | $0.7032$ |
| $1/2$ | $3/10$ | $17/2$ | $1.38261 \times 10^{-1}$ | $5.41095 \times 10^{-2}$ | $0.080851$ | $0.080758$ | $0.080845$ | $0.5560$ |
| $2$ | $4/5$ | $23/4$ | $5.46298 \times 10^{-4}$ | $6.91293 \times 10^{-4}$ | $1.072772$ | $1.071670$ | $1.072763$ | $1.5963$ |
| $2$ | $3/5$ | $5$ | $1.19379 \times 10^{-2}$ | $1.20617 \times 10^{-2}$ | $0.635362$ | $0.634728$ | $0.635351$ | $1.1834$ |
| $2$ | $1/2$ | $5$ | $3.67660 \times 10^{-2}$ | $2.85189 \times 10^{-2}$ | $0.422312$ | $0.421995$ | $0.422300$ | $0.9723$ |
| $2$ | $2/5$ | $21/4$ | $9.82708 \times 10^{-2}$ | $5.55387 \times 10^{-2}$ | $0.202833$ | $0.202682$ | $0.202822$ | $0.7575$ |
| $3$ | $4/5$ | $5$ | $2.25971 \times 10^{-3}$ | $3.10492 \times 10^{-3}$ | $0.938844$ | $0.937577$ | $0.938833$ | $1.4977$ |
| $3$ | $3/5$ | $9/2$ | $4.71427 \times 10^{-2}$ | $3.92583 \times 10^{-2}$ | $0.400016$ | $0.399664$ | $0.400003$ | $0.9897$ |
| $3$ | $1/2$ | $21/4$ | $1.43422 \times 10^{-1}$ | $5.32304 \times 10^{-2}$ | $0.122302$ | $0.122151$ | $0.122291$ | $0.7339$ |

Smaller dimerizations outside this table ($\delta = 1/4$ at $\Delta = 1/2$, $\delta = 3/10$ at
$\Delta = 2$, and $\delta = 2/5$ at $\Delta = 3$) are not admissible at $n_0 = 4$ cells and would
require larger rings ($n_0 \ge 6$ cells).

## Reproduce

From the repository root, with Julia 1.12 in the shared core environment and
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/dimerized_xxz/certify.jl          # all 12 points (~4.5 min)
julia --project=code/julia code/models/dimerized_xxz/check.jl            # fast check (~26 s)
julia --project=code/julia code/models/dimerized_xxz/check.jl --full     # + L = 4, 8 replay (~4.4 min)
julia --project=code/julia code/models/dimerized_xxz/test/runtests.jl    # 65 unit tests (~40 s)
julia --project=code/julia code/models/dimerized_xxz/scripts/scan.jl     # floating-point scan
```

Measured on a 2-core aarch64 Linux host (Julia 1.12.7, `OPENBLAS_NUM_THREADS=1`): `certify.jl`
took 4 m 29 s wall (1.43 GB peak RSS, ~20 s per point), `check.jl` took 26.0 s (1.18 GB peak
RSS), `check.jl --full` took 4 m 21 s (1.38 GB peak RSS), and `test/runtests.jl` passed 65/65
assertions in 39.6 s. Lean 4 verification (`lake build Leaderboard.Records.DimerizedXXZ
Leaderboard`, `leaderboard_audit`, and `leanchecker` on all three new modules) finishes in under
one minute when Mathlib is cached.

## What is rigorous

- **Rigorous (relative to the trusted base):** the exact intra-cell unitary frame change and exact
  reflected RP identity in `Rational{BigInt}`; exact $U(1)$-charge, spin-flip, momentum, and
  lattice-reflection symmetry reduction summing to $4^L$ states; every eigenvalue enclosure of the
  4- and 8-cell rings via `CertifiedGaps.VerifiedSpectra.verified_eigen` under the IEEE binary64 +
  BLAS rounding model (round-to-nearest, gradual underflow, standard $\gamma_{N+8}$ dot-product
  bound valid for any summation order and FMA, Frobenius norms, Ostrowski/polar-factor and Weyl
  bounds); outward-rounded $\log Z$ interval enclosures over complete spectra; exact rational seed
  defects; and both the 48-step interval bound (`certified_gap_bound`) and exact rational doubling
  chain (`rational_gap_chain`). The 14-step Lean 4 theorems in `Leaderboard.Records.DimerizedXXZ`
  prove the gap directly for `physicalSpectrum Δ δ` using only Lean's standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`) and the two seed inequalities at $(4, \beta_0)$.
- **Fast vs. full verification:** `check.jl` verifies the exact frame change, model-local source
  hashes, exact model/RP/seed/parameter equality, the exact reflected RP identity, the exact chain,
  the interval bound, and `results/summary.json`. `check.jl --full` additionally rebuilds and
  re-verifies every 4- and 8-cell block spectrum from scratch and checks that the fresh seed
  defects do not exceed the stored ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$, and the
  8-cell (16-spin) ED reference gaps.

## Layout

Stored results live in [`data/models/dimerized_xxz/`](../../../data/models/dimerized_xxz/); this
directory's `results/` is a relative symlink to that canonical location.

| path | role |
|---|---|
| `IDEAS.md` | route analysis memo and outcome |
| `README.md` | model summary, seeds, bounds, and reproduction instructions |
| `certify.jl` | generates all 12 certificates and `results/summary.json` |
| `check.jl` | verifies all 12 certificates and `results/summary.json` (`--full` replays spectra) |
| `src/DimerizedXXZ.jl` | physical and rotated cell models, exact frame change, exact reflected RP, points |
| `scripts/scan.jl` | floating-point seed and gap scan across $(\Delta, \delta)$ (diagnostic only) |
| `test/runtests.jl` | unit and regression tests (frame change, RP/LDL, physical ED, SSH limit, stored checks) |
| `results/certificate_Delta*_delta*.json` | core-format certificates for each parameter point |
| `results/summary.json` | compact summary of all 12 certified points |

Model-local source files (`src/DimerizedXXZ.jl`, `certify.jl`, `check.jl`) are SHA-256 pinned in
each certificate's `metadata.source_sha256`; core hashes are recorded under `metadata.core_sha256`
as provenance only. No other files are hash-pinned.
