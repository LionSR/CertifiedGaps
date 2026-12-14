# Dimerized spin-1/2 Heisenberg chain in a staggered field

Uniform spectral-gap certificates and companion physical-frame Lean 4 seeded theorems for the
periodic dimerized spin-1/2 antiferromagnetic Heisenberg chain in a staggered longitudinal
magnetic field across $\delta \in \{1/10, 1/5, 3/10, 1/2\}$ and $h \in \{1/2, 1/4, 3/20, 1/10\}$.
All 12 parameter points use complete verified spectra at seed length $n_0 = 4$ two-spin cells
($L = 4, 8$ cells; $N = 8, 16$ spins) and cover every even ring length $L \ge 4$ cells
($N \ge 8$ spins, $4 \mid N$).

| $(\delta, h)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1/10, 1/2)$ | $(4, 11/2)$ | `0.606632` | even $L \ge 4$ cells |
| $(1/10, 1/4)$ | $(4, 49/8)$ | `0.237208` | even $L \ge 4$ cells |
| $(1/5, 1/2)$ | $(4, 11/2)$ | `0.641488` | even $L \ge 4$ cells |
| $(1/5, 1/4)$ | $(4, 6)$ | `0.301053` | even $L \ge 4$ cells |
| $(1/5, 3/20)$ | $(4, 53/8)$ | `0.137030` | even $L \ge 4$ cells |
| $(1/5, 1/10)$ | $(4, 29/4)$ | `0.033209` | even $L \ge 4$ cells |
| $(3/10, 1/2)$ | $(4, 45/8)$ | `0.698514` | even $L \ge 4$ cells |
| $(3/10, 1/4)$ | $(4, 6)$ | `0.396667` | even $L \ge 4$ cells |
| $(3/10, 1/10)$ | $(4, 51/8)$ | `0.223897` | even $L \ge 4$ cells |
| $(1/2, 1/2)$ | $(4, 23/4)$ | `0.869704` | even $L \ge 4$ cells |
| $(1/2, 1/4)$ | $(4, 6)$ | `0.649626` | even $L \ge 4$ cells |
| $(1/2, 1/10)$ | $(4, 49/8)$ | `0.556064` | even $L \ge 4$ cells |

## Model

The dimerized spin-1/2 antiferromagnetic Heisenberg chain in a staggered longitudinal field on a
periodic ring of $L$ two-spin unit cells ($N = 2L$ spins, local cell dimension $d = 4$) has
Hamiltonian

```math
H_L = \sum_{j=1}^L \Bigl[
  (1 + \delta)\, \mathbf{S}_{2j-1} \cdot \mathbf{S}_{2j}
  + (1 - \delta)\, \mathbf{S}_{2j} \cdot \mathbf{S}_{2j+1}
  - h\, (S_{2j-1}^z - S_{2j}^z)
\Bigr],
```

with standard spin-1/2 operators $S^\alpha = \frac{1}{2}\sigma^\alpha$. Ring lengths $L$ count
two-spin unit cells, so an $L$-cell ring contains $N = 2L$ spins. This model unifies
`dimerized_heisenberg` ($h = 0$) and `heisenberg_staggered_field` ($\delta = 0$); notably,
$(1/5, 3/20)$ and $(1/5, 1/10)$ certify uniform gaps inside the small-$(\delta, h)$ region where
neither single-axis $n_0 = 4$ cell ($L = 8$ site) seed alone is admissible.

In the rotated frame described below, the Hamiltonian conserves the $U(1)$ charge
$S_1^z - S_2^z$ (`charge = [0, 1, -1, 0]`) and cell translations, decomposing the $L = 8$ cell
($4^8 = 65{,}536$-dimensional) ring into 77 symmetry blocks of maximum dimension 1,620.

## Reflection positivity

Conjugating the second spin of every two-spin cell by the exact orthogonal $\pi$-rotation
$J = 2i S^y = \bigl(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\bigr)$ via
$W = I_2 \otimes J$ ($U = W^{\otimes L}$ preserves the ring spectrum identically) maps the
intra-cell Hamiltonian to the real symmetric on-site term

```math
o = -(1 + \delta)\bigl(S^x \otimes S^x + (iS^y) \otimes (iS^y) + S^z \otimes S^z\bigr)
    - h\,(S^z \otimes I_2 + I_2 \otimes S^z),
```

which commutes with the cell-swap involution $F = \mathrm{SWAP}_4$ ($F^\top = F$, $F^2 = I_4$,
$F o F = o$), and maps the inter-cell bond to the exact rational reflected reflection-positive form

```math
-h_{\mathrm{bond}} = (1 - \delta) \sum_{P \in \{S^x, iS^y, S^z\}}
  (I_2 \otimes P) \otimes \bigl(F\,(I_2 \otimes P)\,F\bigr)
```

for every $\delta \le 1$ and every $h \in \mathbb{R}$. Both the frame conjugation identity
(`frame_identity`) and the reflected reflection-positivity identity (`rotated_rp`) are verified in
exact `Rational{BigInt}` arithmetic in `src/DimerizedHeisenbergStaggered.jl`, checked on every run
of `check.jl`, and proved in Lean 4 in
`code/leaderboard/Leaderboard/Models/DimerizedHeisenbergStaggered.lean` (`physicalSpectrum_eq`).

## Seeds and certified bounds

All 12 certificates use complete verified spectra of the 4-cell ($N = 8$) and 8-cell ($N = 16$)
rings ($n_0 = 4$), with maximum verified eigenvalue enclosure radius $1.79 \times 10^{-8}$. Every
point also carries a companion 14-step Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.DimerizedHeisenbergStaggered` stated directly for `physicalSpectrum δ h`.

| $(\delta, h)$ | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ upper bound | $\varepsilon_\tau$ upper bound | interval bound $\ge$ | Lean 4 bound $>$ | $\Delta_{16}$ (ED) |
|---|---|---:|---:|---:|---:|---:|
| $(1/10, 1/2)$ | $(4, 11/2)$ | `0.009987112` | `0.010565636` | `0.606632` | `0.606622` | `1.2441` |
| $(1/10, 1/4)$ | $(4, 49/8)$ | `0.070200227` | `0.044438864` | `0.237208` | `0.237199` | `0.8383` |
| $(1/5, 1/2)$ | $(4, 11/2)$ | `0.008024803` | `0.009015030` | `0.641488` | `0.641478` | `1.2817` |
| $(1/5, 1/4)$ | $(4, 6)$ | `0.049731052` | `0.035744682` | `0.301053` | `0.301044` | `0.9121` |
| $(1/5, 3/20)$ | $(4, 53/8)$ | `0.116188525` | `0.053083129` | `0.137030` | `0.137021` | `0.7538` |
| $(1/5, 1/10)$ | $(4, 29/4)$ | `0.177543520` | `0.054179396` | `0.033209` | `0.033201` | `0.6814` |
| $(3/10, 1/2)$ | $(4, 45/8)$ | `0.005670548` | `0.005823543` | `0.698514` | `0.698504` | `1.3419` |
| $(3/10, 1/4)$ | $(4, 6)$ | `0.029352889` | `0.021524135` | `0.396667` | `0.396657` | `1.0212` |
| $(3/10, 1/10)$ | $(4, 51/8)$ | `0.074018104` | `0.042356491` | `0.223897` | `0.223888` | `0.8552` |
| $(1/2, 1/2)$ | $(4, 23/4)$ | `0.001707563` | `0.002252770` | `0.869704` | `0.869695` | `1.5172` |
| $(1/2, 1/4)$ | $(4, 6)$ | `0.005952290` | `0.005900275` | `0.649626` | `0.649617` | `1.2942` |
| $(1/2, 1/10)$ | $(4, 49/8)$ | `0.010217573` | `0.008946897` | `0.556064` | `0.556055` | `1.2074` |

Exact rational seed defects $\varepsilon_{\mathrm{s}}$ and $\varepsilon_\tau$ are stored in each
`results/certificate_*.json` file.

## Reproduce

Run all commands from the repository root using the shared core environment (`code/julia`):

```sh
# Unit and regression tests (21.9 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
    code/models/dimerized_heisenberg_staggered/test/runtests.jl

# Fast certificate check: source hashes, frame identity, exact RP, chains, bounds (22.5 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
    code/models/dimerized_heisenberg_staggered/check.jl

# Full spectral replay from scratch for all 12 points (22 m 26 s, peak RSS 1.59 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
    code/models/dimerized_heisenberg_staggered/check.jl --full

# Regenerate all 12 certificates from scratch (22 m 41 s, peak RSS 1.58 GB)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
    code/models/dimerized_heisenberg_staggered/certify.jl
```

## What is rigorous

- **Exact frame equivalence and reflection positivity:** verified in exact `Rational{BigInt}`
  arithmetic by `frame_identity` and `rotated_rp` (`src/DimerizedHeisenbergStaggered.jl`) and
  proved in Lean 4 (`Leaderboard.Models.DimerizedHeisenbergStaggered.physicalSpectrum_eq`).
- **Seed spectra and defect enclosures:** computed by `CertifiedGaps.VerifiedSpectra` and
  `CertifiedGaps.GapCertificates.certify_point`. Every $(Q, k)$ symmetry block is built exactly,
  its eigenpairs are enclosed via `verified_eigen` under the IEEE binary64 rounding model (round
  to nearest, gradual underflow, standard $\gamma_n$ dot-product bound valid for any BLAS
  summation order and FMA) with Weyl/Ostrowski/polar-factor perturbation bounds, and
  $\log Z_L(\beta)$ and the seed defects $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ are
  accumulated in outward-rounded interval arithmetic (`IntervalArithmetic`).
- **Doubling recurrence and gap bounds:** the 48-step interval bound is computed by
  `CertifiedGaps.certified_gap_bound` and re-verified by `check.jl`; the companion 14-step
  rational chains are checked inside the Lean 4 kernel (`decide +kernel`) in
  `Leaderboard.Chains.DimerizedHeisenbergStaggered` and
  `Leaderboard.Records.DimerizedHeisenbergStaggered`, depending only on Lean's standard axioms
  (`propext`, `Classical.choice`, `Quot.sound`).
- **Diagnostics (not certificates):** `scripts/scan.jl` and the $\Delta_{16}$ ED column above are
  floating-point diagnostics only.

## Layout

| Path | Content |
|---|---|
| `README.md` | Summary, conventions, certified bounds, and reproduction commands |
| `IDEAS.md` | Route analysis memo and outcome |
| `certify.jl` | Certificate generator for `POINTS` (hash-pinned in certificates) |
| `check.jl` | Standalone checker (`--full` replays all 4- and 8-cell spectra; hash-pinned) |
| `src/DimerizedHeisenbergStaggered.jl` | Exact rational physical/rotated `RingModel`, frame check, RP certificate (hash-pinned) |
| `src/points.jl` | List of certified `(delta, h, n0, β0)` points (outside `SOURCES`) |
| `scripts/scan.jl` | Floating-point $n_0 = 4$ cell seed and 16-spin gap diagnostic scan |
| `test/runtests.jl` | Unit tests for frame equivalence, exact RP, and physical/rotated spectral match |
| `results/` | Relative symlink to `../../../data/models/dimerized_heisenberg_staggered/` |
