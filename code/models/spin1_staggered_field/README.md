# Spin-1 Heisenberg chain in a staggered field

We certify uniform spectral gaps and unique ground states for the periodic spin-1 Heisenberg
antiferromagnetic chain in a staggered magnetic field at seven fields
$h \in \{4, 3, 2, 3/2, 1, 3/4, 7/10\}$. Every certificate uses a coupled half-length seed at
$n_0 = 6$ sites (complete verified 6-site spectrum and rigorous Rayleigh–Ritz upper bounds on all
14 real symmetry blocks of the 12-site ring via `CertifiedGaps.RitzBounds`), proving a uniform gap
for every even ring length $L \ge 6$ sites. Every point also carries a companion 14-step Lean 4
theorem in `Leaderboard.Records.SpinOneStaggeredField` stated directly for the physical
staggered-field spectrum (`physicalSpectrum`). Decimal bounds below are rounded **down**; exact
rationals are stored in `results/`.

| staggered field $h$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $4$ | $(6, 7/4)$ | $3.331408$ | every even $L \ge 6$ sites |
| $3$ | $(6, 15/8)$ | $2.499779$ | every even $L \ge 6$ sites |
| $2$ | $(6, 17/8)$ | $1.622601$ | every even $L \ge 6$ sites |
| $3/2$ | $(6, 9/4)$ | $1.152767$ | every even $L \ge 6$ sites |
| $1$ | $(6, 5/2)$ | $0.619806$ | every even $L \ge 6$ sites |
| $3/4$ | $(6, 11/4)$ | $0.285022$ | every even $L \ge 6$ sites |
| $7/10$ | $(6, 23/8)$ | $0.198654$ | every even $L \ge 6$ sites |

## Model

On a periodic ring of $L$ spin-1 sites (one site per unit cell, so $L$ and $n_0$ count sites),

```math
H_L = \sum_{j=1}^L \mathbf{S}_j \cdot \mathbf{S}_{j+1} - h \sum_{j=1}^L (-1)^j S_j^z,
\qquad \mathbf{S}_j^2 = 2I, \quad h > 0.
```

Unlike the spin-1/2 staggered-field chain (which is gapless at $h = 0$), the spin-1 chain is
gapped in the Haldane phase at $h = 0$ ($\Delta \approx 0.4105$) and the staggered field breaks
the SPT protecting symmetries, so the gap remains open along the entire ray $h \in [0, \infty)$.

Using the integer spin-1 matrices of `CertifiedGaps.Spins.integer_spin_one` ($x = \sqrt{2} S^x$,
$a = \sqrt{2} i S^y$ real antisymmetric, $S^z = \mathrm{diag}(1, 0, -1)$), conjugating every odd
site by the exact real symmetric involution $R_1 = e^{i\pi S^y} = \mathrm{antidiag}(1, -1, 1)$
maps the staggered field to a uniform on-site term $o_{\mathrm{rot}} = -h S^z$ and every bond to
$h_{\mathrm{rot}} = -(S^z \otimes S^z + \frac{1}{2} x \otimes x + \frac{1}{2} a \otimes a)$.
The one-site rotated `RingModel` (`site_model` in `src/SpinOneStaggeredField.jl`) conserves
$|S^z| \bmod 2$ (`charge = [1, 0, 1]`, `modulus = 2`) and trivial lattice reflection
(`reflection = I`), splitting the $3^{12} = 531{,}441$ states of the 12-site ring into 14 real
symmetric blocks of dimension at most $22{,}156$. Exact equivalence to the physical Hamiltonian
on every even ring is verified in `verify_sublattice_rotation()`, in `test/runtests.jl`, and
formally proved in Lean 4 (`Leaderboard.Models.SpinOneStaggeredField.physicalSpectrum_eq`).

## Reflection positivity

In the rotated frame, with no internal cell reflection ($F = I$),

```math
-h_{\mathrm{rot}} = \tfrac{1}{2}\, x \otimes x + \tfrac{1}{2}\, a \otimes a + S^z \otimes S^z,
\qquad o_{\mathrm{rot}} = -h S^z,
```

where $x$ and $S^z$ are real symmetric, $a$ is real antisymmetric, $o_{\mathrm{rot}}$ is real
symmetric, and the weights $(1/2, 1/2, 1)$ are positive rationals. `site_rp` verifies this
identity over `Rational{BigInt}` via `CertifiedGaps.RingModels.rp_certificate` and `verify_rp` in
`certify.jl`, `check.jl`, and `test/runtests.jl`.

## Seeds and certified bounds

All seven points use coupled half-length seeds at $n_0 = 6$ sites (`coupled_seed_bounds`),
combining the complete verified 6-site spectrum ($3^6 = 729$) with rigorous Rayleigh–Ritz upper
bounds on 8 (charge 0) and 4 (charge 1) levels of each of the 14 real blocks of the 12-site ring.
Each seed defect is padded upward by $10^{-8}$ (`PAD`) on the $10^{-15}$ grid so fresh LAPACK and
Lanczos enclosures reproduce across hosts.

| $h$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | gap $\ge$ (interval) | gap $>$ (chain) | gap $>$ (Lean 4) | $\Delta_{12}$ (Ritz) |
|---|---|---:|---:|---:|---:|---:|---:|
| $4$ | $7/4$ | $2.81071 \times 10^{-4}$ | $1.28038 \times 10^{-3}$ | $3.331408$ | $3.327787$ | $3.331376$ | $5.7700$ |
| $3$ | $15/8$ | $8.40003 \times 10^{-4}$ | $4.01010 \times 10^{-3}$ | $2.499779$ | $2.496400$ | $2.499749$ | $4.7062$ |
| $2$ | $17/8$ | $3.50018 \times 10^{-3}$ | $1.33324 \times 10^{-2}$ | $1.622601$ | $1.621111$ | $1.622575$ | $3.5965$ |
| $3/2$ | $9/4$ | $8.41406 \times 10^{-3}$ | $3.00822 \times 10^{-2}$ | $1.152767$ | $1.151359$ | $1.152742$ | $3.0062$ |
| $1$ | $5/2$ | $2.53602 \times 10^{-2}$ | $7.46311 \times 10^{-2}$ | $0.619806$ | $0.619172$ | $0.619784$ | $2.3658$ |
| $3/4$ | $11/4$ | $5.05106 \times 10^{-2}$ | $1.27691 \times 10^{-1}$ | $0.285022$ | $0.284734$ | $0.285001$ | $2.0110$ |
| $7/10$ | $23/8$ | $5.97733 \times 10^{-2}$ | $1.42310 \times 10^{-1}$ | $0.198654$ | $0.198516$ | $0.198635$ | $1.9356$ |

At $h = 5/8$ and below, coupled $n_0 = 6$ seeds are no longer admissible and certifying smaller
fields requires an uncoupled $L = 12$ bound or larger rings ($n_0 \ge 8$).

## Reproduce

From the repository root, with Julia 1.12 in the shared core environment and
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia code/models/spin1_staggered_field/certify.jl          # all 7 points (~2.3 min)
julia --project=code/julia code/models/spin1_staggered_field/check.jl            # fast check (~34 s)
julia --project=code/julia code/models/spin1_staggered_field/check.jl --full     # + fresh L = 12 Ritz (~2.1 min)
julia --project=code/julia code/models/spin1_staggered_field/test/runtests.jl    # 38 unit tests (~46 s)
julia --project=code/julia code/models/spin1_staggered_field/scripts/scan.jl     # screening scan
```

Measured on a 2-core aarch64 Linux host (Julia 1.12.7, `OPENBLAS_NUM_THREADS=1`): `certify.jl`
took 2 m 16 s wall (1.35 GB peak RSS, ~12 s per point after compilation), `check.jl` took 34.3 s
(1.27 GB peak RSS), `check.jl --full` took 2 m 06 s (1.48 GB peak RSS), and `test/runtests.jl`
passed 38/38 assertions in 46.3 s. Lean 4 verification
(`lake build Leaderboard.Records.SpinOneStaggeredField Leaderboard`, `leaderboard_audit`, and
`leanchecker` on all three new modules) finishes in under one minute when Mathlib is cached.

## What is rigorous

- **Rigorous (relative to the trusted base):** the exact sublattice rotation and exact RP
  factorization in `Rational{BigInt}`; exact symmetry splitting of the 6- and 12-site rings;
  complete 6-site eigenvalue enclosures via `CertifiedGaps.VerifiedSpectra.verified_eigen` and
  12-site Rayleigh–Ritz upper bounds via `CertifiedGaps.RitzBounds.partial_ring_spectrum` under
  the IEEE binary64 + BLAS rounding model (round-to-nearest, gradual underflow, standard $\gamma_n$
  dot-product bounds valid for any summation order and FMA, Gershgorin shift, Ostrowski/Weyl
  bounds; KrylovKit Lanczos vectors are untrusted trial bases); outward-rounded $\log Z$ interval
  enclosures; the exact coupling identity with $P_{\mathrm{s}}(6, \beta_0) \le 1$ (even $n_0$,
  reflection positivity); upward defect padding by $10^{-8}$; and the recurrence bounds
  (`certified_gap_bound` and `rational_gap_chain`). The Lean 4 theorems in
  `Leaderboard.Records.SpinOneStaggeredField` prove the gap directly for `physicalSpectrum h` using
  only Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`) and the two seed
  inequalities at $(6, \beta_0)$.
- **Fast vs. full verification:** `check.jl` verifies the exact sublattice rotation, model-local
  source hashes, exact model/RP/seed/parameter equality, SHA-256 of each `partial_h*_L12.json`,
  a freshly verified 6-site spectrum, the exact chain, the interval bound, and `results/summary.json`.
  `check.jl --full` additionally recomputes every 12-site Rayleigh–Ritz partial spectrum from
  scratch and requires the fresh coupled defects not to exceed the stored ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$, and the
  12-site Ritz gap estimates $\Delta_{12}$.

## Layout

Stored results live in [`data/models/spin1_staggered_field/`](../../../data/models/spin1_staggered_field/);
this directory's `results/` is a relative symlink to that canonical location.

| path | role |
|---|---|
| `IDEAS.md` | route analysis memo and outcome |
| `README.md` | model summary, seeds, bounds, and reproduction instructions |
| `certify.jl` | generates all 7 coupled certificates, partial spectra, and `results/summary.json` |
| `check.jl` | verifies all 7 certificates and `results/summary.json` (`--full` recomputes $L = 12$ Ritz) |
| `src/SpinOneStaggeredField.jl` | exact model, sublattice rotation, exact RP, Ritz helpers, points |
| `scripts/scan.jl` | screening scan comparing $n_0 = 4$ complete and $n_0 = 6$ coupled Ritz seeds |
| `test/runtests.jl` | unit and regression tests (rotation, RP/LDL, dense physical ED, Ritz vs complete, stored checks) |
| `results/certificate_h*_n6.json` | core-format coupled certificates for each field $h$ |
| `results/partial_h*_L12.json` | 12-site Rayleigh–Ritz upper bounds, SHA-256 pinned in each certificate |
| `results/summary.json` | compact summary of all 7 certified points |

Model-local source files (`src/SpinOneStaggeredField.jl`, `certify.jl`, `check.jl`) and each
`results/partial_h*_L12.json` are SHA-256 pinned in the certificates; core hashes are recorded
under `metadata.core_sha256` as provenance only.
