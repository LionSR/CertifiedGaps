# Transverse-field Ising model with longitudinal field

**Certified at 36 parameter points** (the original 30-point $n_0 = 6$ grid plus 6 new smaller-$h$
points at $h = 1/40$ and $g = 1, h = 3/100$). For 12 existing points (including the $E_8$ critical
line $g = 1$) and the 6 new points, coupled half-length seeds at $n_0 = 10$ sites (complete
verified 10-site spectra and rigorous Rayleigh–Ritz lower bounds on $Z_{20}$ via core
`RitzBounds`) sharply improve the lower bounds (up to $3.91\times$ at $g = 1, h = 1/20$:
$0.076338 \to 0.298751$). All 30 original $n_0 = 6$ certificates (backing the Lean 4 theorems)
keep every certified number unchanged.

| parameters | seed $(n_0 \text{ sites}, \beta_0)$ | certified gap $\ge$ (interval bound) | lengths covered |
|---|---|---:|---|
| 30 grid points $`g \in \{1/4, \dots, 2\} \times h \in \{1/20, \dots, 1\}`$ | $(6, 2\text{ to }97/4)$ or coupled $(10, 13/4\text{ to }7)$ | $0.2987$ ($g = 1, h = 1/20$) to $4.5202$ ($g = 3/4, h = 1$) | every even $L \ge 6$ |
| 6 smaller-$h$ points ($h = 1/40$ for $g \ne 1$; $g = 1, h = 3/100$) | coupled $(10, 13/4\text{ to }31)$ | $0.0469$ ($g = 1, h = 3/100$) to $1.1190$ ($g = 2, h = 1/40$) | even $L \ge 6$ ($g \ge 3/4$) or $L \ge 10$ ($g \le 1/2$) |

## Model

In Pauli normalization on a periodic ring of $L$ spin-1/2 sites (one site per unit cell, so
lengths count sites),

```math
H_L = -\sum_{j=1}^L Z_j Z_{j+1} - g \sum_{j=1}^L X_j - h \sum_{j=1}^L Z_j,
```

on the 30-point grid $`g \in \{1/4, 1/2, 3/4, 1, 3/2, 2\} \times h \in \{1/20, 1/10, 1/4, 1/2, 1\}`$.
For $h > 0$ the model is non-integrable and the $\mathbb{Z}_2$ spin-flip symmetry is broken, so no
additive charge is conserved; the core splits each ring by lattice momentum only. The site
reflection $x \mapsto -x$ (on-site $P = I$, valid because the bond $Z \otimes Z$ is mirror
symmetric) maps momentum $k$ to $-k$; since the model is real, the core builds every momentum
block as a real symmetric matrix. The model is the core
`RingModel(2, -Z⊗Z, -gX - hZ; reflection = I)` built by `longitudinal(g, h)` in
`src/LongitudinalCertificate.jl`; the constructor checks the reflection exactly.

## Reflection positivity

The certificate frame is the physical $\sigma^z$ frame: the unitary relating it to $H_L$ is the
identity. There the bond satisfies

```math
-h_{\text{bond}} = Z \otimes Z \qquad (C_1 = Z,\text{ real symmetric, weight } 1),
```

and the on-site term $o = -gX - hZ$ is real symmetric. The core `verify_rp` checks this identity
in exact rational arithmetic when a certificate is made and again in every check;
`test/runtests.jl` checks, at all 30 points and against independently written Pauli matrices, that
the identity is an exact frame change to the physical model (core `is_frame_change`), and that
the core's exact LDL† factorization also finds an RP certificate.

## Seeds and certified bounds

Every point uses $n_0 = 6$ with the $\beta_0 \in \frac14\mathbb{Z}$ of the table `BETA0` (chosen by
the floating-point scan `scripts/scan.jl`). The core encloses the complete spectra of the 6- and
12-site rings (real momentum blocks $0 \le k \le L/2$; largest block 352; eigenvalue radii
below $1.1 \times 10^{-9}$), encloses $\log Z$, rounds the seed defects up to the grid
$10^{-15}$, and applies `certified_gap_bound` (interval bound) and `rational_gap_chain` (exact
chain). The exact
$(n_0, \beta_0, \varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ and bounds of all points are in
[`results/seeds.json`](results/seeds.json); every
$\varepsilon_{\mathrm{s}}, \varepsilon_\tau$ is at most the seed defect assumed for that point in
[`code/lean/CertifiedGaps/Models/IsingLongitudinal.lean`](../../lean/CertifiedGaps/Models/IsingLongitudinal.lean)
(read with the core `lean_points` and checked exactly by `check.jl`).

Certified gap lower bounds, interval bound $\Delta_L \ge$ / exact chain bound $\Delta_L >$ (with
$\beta_0$ in parentheses):

| $g \setminus h$ | 1/20 | 1/10 | 1/4 | 1/2 | 1 |
|---:|---:|---:|---:|---:|---:|
| 1/4 | 0.5324 / 0.5319 (97/4) | 1.0743 / 1.0734 (55/4) | 2.6130 / 2.6111 (13/2) | 3.1474 / 3.1451 (11/2) | 3.2536 / 3.2512 (21/4) |
| 1/2 | 0.4572 / 0.4567 (13) | 0.9639 / 0.9631 (8) | 2.5217 / 2.5189 (9/2) | 3.6891 / 3.6860 (4) | 4.3080 / 4.3048 (4) |
| 3/4 | 0.3171 / 0.3167 (8) | 0.7714 / 0.7708 (21/4) | 2.1066 / 2.1048 (7/2) | 3.2211 / 3.2174 (7/2) | 4.5202 / 4.5166 (7/2) |
| 1 | 0.07634 / 0.07628 (13/2) | 0.5043 / 0.5039 (17/4) | 1.6097 / 1.6076 (3) | 2.7693 / 2.7672 (3) | 4.2864 / 4.2822 (3) |
| 3/2 | 0.1692 / 0.1690 (7/2) | 0.3601 / 0.3596 (13/4) | 1.0557 / 1.0546 (11/4) | 2.1303 / 2.1278 (5/2) | 3.7706 / 3.7655 (5/2) |
| 2 | 0.9121 / 0.9114 (9/4) | 0.9643 / 0.9636 (9/4) | 1.2729 / 1.2715 (9/4) | 2.0010 / 1.9996 (9/4) | 3.4989 / 3.4957 (2) |

The interval bounds capture $`9\text{–}82\%`$ of the 12-site numerical gap and are at least the
previous certificates' bounds at every point. The symmetric threshold
$\varepsilon_* \approx 0.12731$ is sufficient but not necessary: at $g = 1, h = 1/20$ the $n_0 = 6$
seed has $\varepsilon_{\mathrm{s}} \approx 0.184$ and $\varepsilon_\tau \approx 0.0074$, which
closes under the asymmetric recurrence.

### Coupled $n_0 = 10$ seeds (`results/certificate_g<g>_h<h>_n10.json.gz`)

By the coupling identity and $P_{\mathrm{s}}(10, \beta_0) \le 1$, the 10-site complete verified
spectrum and 20-site Rayleigh–Ritz lower bounds on $Z_{20}$ (8 levels in each of the 11 real
symmetric momentum blocks, max dim $52{,}488$, with $10^{-8}$ upward defect padding on the
$10^{-15}$ grid) certify 18 points (12 improvements on the original grid + 6 new points at
$h < 1/20$). Sixteen points bridge $L \in \{6, 8\}$ via verified spectral gaps to preserve
$L_0 = 6$; at $(1/4, 1/40)$ and $(1/2, 1/40)$, the finite-volume false-vacuum splitting
$2Lh$ at $L = 6, 8$ lies below the $L \ge 10$ certified bound, so $L_0 = 10$.

| $(g, h)$ | $L_0$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Exact chain $\Delta_L >$ | Previous ($n_0 = 6$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(1/4, 1/40)$ | 10 | $31$ | $5.043 \times 10^{-7}$ | $9.987 \times 10^{-7}$ | $0.414831$ | $0.414422815$ | new |
| $(1/2, 1/40)$ | 10 | $107/4$ | $6.167 \times 10^{-6}$ | $1.232 \times 10^{-5}$ | $0.386885$ | $0.386412107$ | new |
| $(3/4, 1/40)$ | 6 | $15$ | $3.587 \times 10^{-3}$ | $7.163 \times 10^{-3}$ | $0.264652$ | $0.264441762$ | new |
| $(3/4, 1/4)$ | 6 | $21/4$ | $1.017 \times 10^{-7}$ | $9.603 \times 10^{-7}$ | $2.488464$ | $2.486053300$ | $2.106636$ |
| $(1, 3/100)$ | 6 | $10$ | $7.367 \times 10^{-2}$ | $1.428 \times 10^{-1}$ | $0.046957$ | $0.046918349$ | new |
| $(1, 1/20)$ | 6 | $7$ | $2.120 \times 10^{-2}$ | $4.356 \times 10^{-2}$ | $0.298751$ | $0.298524804$ | $0.076338$ |
| $(1, 1/10)$ | 6 | $5$ | $1.905 \times 10^{-3}$ | $5.572 \times 10^{-3}$ | $0.860246$ | $0.859612851$ | $0.504297$ |
| $(1, 1/4)$ | 6 | $9/2$ | $7.718 \times 10^{-6}$ | $7.724 \times 10^{-5}$ | $1.928568$ | $1.927160261$ | $1.609689$ |
| $(1, 1/2)$ | 6 | $9/2$ | $6.464 \times 10^{-8}$ | $5.913 \times 10^{-7}$ | $3.010758$ | $3.007946028$ | $2.769333$ |
| $(3/2, 1/40)$ | 6 | $9/2$ | $3.411 \times 10^{-2}$ | $9.794 \times 10^{-2}$ | $0.266916$ | $0.266564646$ | new |
| $(3/2, 1/20)$ | 6 | $9/2$ | $2.725 \times 10^{-2}$ | $7.802 \times 10^{-2}$ | $0.331220$ | $0.330868094$ | $0.169181$ |
| $(3/2, 1/10)$ | 6 | $4$ | $1.217 \times 10^{-2}$ | $4.600 \times 10^{-2}$ | $0.535254$ | $0.534858915$ | $0.360114$ |
| $(3/2, 1/4)$ | 6 | $15/4$ | $5.897 \times 10^{-4}$ | $3.437 \times 10^{-3}$ | $1.294805$ | $1.293115961$ | $1.055710$ |
| $(3/2, 1/2)$ | 6 | $15/4$ | $6.947 \times 10^{-6}$ | $5.400 \times 10^{-5}$ | $2.407543$ | $2.405853813$ | $2.130332$ |
| $(2, 1/40)$ | 6 | $13/4$ | $2.214 \times 10^{-3}$ | $1.137 \times 10^{-2}$ | $1.119022$ | $1.118047796$ | new |
| $(2, 1/20)$ | 6 | $13/4$ | $2.111 \times 10^{-3}$ | $1.087 \times 10^{-2}$ | $1.133268$ | $1.132293620$ | $0.912136$ |
| $(2, 1/10)$ | 6 | $13/4$ | $1.753 \times 10^{-3}$ | $9.115 \times 10^{-3}$ | $1.188551$ | $1.187576883$ | $0.964312$ |
| $(2, 1/4)$ | 6 | $13/4$ | $5.741 \times 10^{-4}$ | $3.170 \times 10^{-3}$ | $1.518032$ | $1.516083442$ | $1.272893$ |

### Bounds proved in Lean

The Lean 4 theorems cover the 30 points of the $n_0 = 6$ grid, not the coupled $n_0 = 10$ seeds and
not the six points with smaller $h$. The leaderboard records
(`code/leaderboard/Leaderboard/Records/IsingLongitudinal.lean`) prove between $0.076316$ (at $g = 1$,
$h = 1/20$) and $3.704950$ (at $g = 3/2$, $h = 1$); the model file
(`code/lean/CertifiedGaps/Models/IsingLongitudinal.lean`), written with coarser rounded defects,
between $0.0754$ and $3.7032$ at the same points. The seeds are hypotheses except at $g = 1/4$,
$h = 1/20$, where the kernel proves them and the bound is $0.392280$. All values are rounded down.

## Reproduce

From the repository root, in the core environment `code/julia/` (this model has no environment of
its own), with Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/tfim_longitudinal/certify.jl --ritz      # 772 s (18 points)
julia --project=code/julia code/models/tfim_longitudinal/certify.jl --complete  # ~126 s (30 points)
julia --project=code/julia code/models/tfim_longitudinal/check.jl               #  37 s (48 certs)
julia --project=code/julia code/models/tfim_longitudinal/check.jl --full        # 766 s (48 certs)
julia --project=code/julia code/models/tfim_longitudinal/test/runtests.jl       #  55 s (224 tests)
julia --project=code/julia code/models/tfim_longitudinal/scripts/scan.jl        #  71 s
julia --project=code/julia code/models/tfim_longitudinal/scripts/ritz_scan.jl   #  20-site scan
```

Measured run times for `--ritz`, `check.jl`, `check.jl --full`, and `test/runtests.jl` are
wall-clock on a 2-core ARM server (peak RSS 1.49 GB); `--complete` and `scripts/scan.jl` are
from the original run. `certify.jl` accepts optional point indices and `--reuse-partial`.

## What is rigorous

- **Checked by `check.jl`:** per complete $n_0 = 6$ certificate, the core `check_point` against
  the grid point's definition (enforced model-local source hashes `SOURCES`, stored model and
  reflection, RP factor, seed, params, Lean seed constants, exact RP identity, rational chain,
  interval bound) plus `results/seeds.json`. Per coupled $n_0 = 10$ certificate, `check_point`
  with a freshly verified 10-site spectrum against the SHA-256-pinned 20-site Ritz bounds
  (`results/partial_g<g>_h<h>_L20.json.gz`), fresh verified finite bridge gaps at $L \in \{6, 8\}$
  (where $L_0 = 6$), and `results/ritz_summary.json`. `--full` also re-encloses all 30 complete
  6-/12-site spectra and recomputes all 18 20-site Rayleigh–Ritz partial spectra from scratch.
- **Trusted base:** exact rational arithmetic (RP identity, reflection, chain);
  `IntervalArithmetic` for block entries, $\log Z$ and the defects; and the eigenvalue enclosure
  `CertifiedGaps.VerifiedSpectra.verified_eigen` and Rayleigh–Ritz bound
  `CertifiedGaps.RitzBounds.ritz_upper_bounds` under the IEEE binary64 + BLAS rounding model
  (round to nearest, $|\mathrm{fl}(\sum a_i b_i) - \sum a_i b_i| \le \gamma_K \sum |a_i b_i|$ for
  any summation order and FMA, every block being real; Frobenius norms; an underflow allowance),
  then Courant–Fischer, Ostrowski or polar-factor, and Weyl bounds. Gradual underflow is checked
  at load time; BLAS runs single-threaded; KrylovKit Lanczos is an untrusted proposer.
- **Floating-point only:** `scripts/scan.jl`, `results/scan.json`, and the 20-site reference gaps.

## Layout

Stored results live in [`data/models/tfim_longitudinal/`](../../../data/models/tfim_longitudinal/);
this directory's `results/` is a relative symlink to that canonical location.

| path | role |
|---|---|
| `certify.jl` | runs `certify_point` for $n_0 = 6$ (`--complete`) and coupled $n_0 = 10$ (`--ritz`) |
| `check.jl` | checker entry point (`--full` replays all 6-/12-site spectra and 20-site Ritz bounds) |
| `src/LongitudinalCertificate.jl` | model, reflection, RP factor, $n_0 = 6$ grid, `SOURCES`, Lean seeds, seed table |
| `src/RitzSeeds.jl`, `src/ritz_points.jl` | coupled $n_0 = 10$ Ritz configuration, 20-site partial spectrum builder, finite bridge |
| `scripts/scan.jl`, `scripts/ritz_scan.jl` | $n_0 = 6$ floating-point scan and $n_0 = 10$ Ritz $\beta_0$ scan |
| `scripts/refresh_metadata.jl` | refreshes only `metadata` of the 30 $n_0 = 6$ certificates while preserving all numbers |
| `test/runtests.jl` | frame, reflection, RP, spectra vs ED, fast checks, coupled seeds, tampering, seed table |
| `METHOD.md`, `IDEAS.md` | pipeline details and route analysis |
| `results/certificate_g<g>_h<h>.json.gz`, `results/seeds.json` | 30 complete $n_0 = 6$ certificates (Lean inputs) and exact seed table |
| `results/certificate_g<g>_h<h>_n10.json.gz`, `results/partial_g<g>_h<h>_L20.json.gz`, `results/ritz_summary.json` | 18 coupled $n_0 = 10$ certificates, pinned 20-site Ritz bounds, and summary |
| `results/scan.json` | floating-point scan diagnostics |

No file is hash-pinned by its working-tree path; `src/ritz_points.jl` is deliberately outside
`SOURCES` so adding coupled points leaves existing certificates' hashes valid.

## History

- Added 18 coupled $n_0 = 10$ Ritz certificates (`src/RitzSeeds.jl`, 20-site Rayleigh–Ritz lower
  bounds on $Z_{20}$, finite bridge $L \in \{6, 8\}$ where $\Delta_6, \Delta_8 \ge \Delta_{\mathrm{cert}}$):
  12 tightened grid points (including $g = 1, h = 1/20$: $0.076338 \to 0.298751$) and 6 new
  smaller-$h$ points ($h = 1/40$ for $g \ne 1$ plus $g = 1, h = 3/100$). All 30 original $n_0 = 6$
  certificates kept every certified number identical to before (metadata refreshed via
  `scripts/refresh_metadata.jl`).

Migrated from `certificates/tfim_longitudinal/` and later tidied to the standard layout (the
earlier audits, reports and migration records are in the git history). The certificates were
then regenerated with the shared core pipeline: the local momentum-block builder, polar/Weyl
enclosure with its own rounding constants (stored radius $2\eta$), local $\log Z$, checks and
audit scripts were replaced by `RingModel` + `certify_gap` + `check_certificate`, at the same
seeds. Every $\varepsilon_{\mathrm{s}}, \varepsilon_\tau$ decreased (e.g. $g = 1/4, h = 1/20$:
$\varepsilon_{\mathrm{s}}$ $9.06 \times 10^{-6} \to 1.21 \times 10^{-6}$), and the interval
bound grew at every point (smallest bound $0.07633 \to 0.07634$; $0.3923 \to 0.5324$ at
$g = 1/4, h = 1/20$; $2.7276 \to 4.3080$ at $g = 1/2, h = 1$). The exact chain bound is up to
$`0.13\%`$ below the old interval bound at 13 points (e.g. $0.07628$ at $g = 1, h = 1/20$).
See `METHOD.md`.
The model-local `Project.toml`/`Manifest.toml` were then removed: everything runs in the core
environment (`--project=code/julia`), and the certificates were regenerated with identical seeds.
Later the model was routed through the core drivers `certify_point`, `check_point` and
`lean_points` (replacing the model-local certify loop, checker and Lean regex), the scan through
`float_ring_spectrum` and `seed_record`, and the site reflection ($P = I$) and the params
$(g, h)$ were added to every certificate. At the same seeds the real blocks halve the largest
eigenvalue radius ($2.6 \to 1.1 \times 10^{-9}$); no defect or bound got worse (17 values of
$\varepsilon_{\mathrm{s}}$ and 18 of $\varepsilon_\tau$ decreased in the last digits of the
$10^{-15}$ grid, and 7 chain bounds grew).
