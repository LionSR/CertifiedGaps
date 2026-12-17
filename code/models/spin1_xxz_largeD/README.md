# Spin-1 XXZ chain with single-ion anisotropy

Certified uniform spectral gaps for the periodic spin-1 XXZ chain with single-ion anisotropy $D$,
spanning both the easy-plane ($\Delta = 0$ XY-$D$, $\Delta = 1/2$) and easy-axis ($\Delta = 2, 3$)
regimes of the large-$D$ phase, using coupled half-length $n_0 = 6$ seeds ($L = 6$ complete
verified spectra plus $L = 12$ sparse Rayleigh–Ritz lower bounds). Every point is formalized
end-to-end in Lean 4 directly in the physical Cartesian spin-1 basis, covering every even ring
of $L \ge 6$ sites.

| $(\Delta, D)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(0, 6)$ | $(6, 13/8)$ | $1.807528$ | even $L \ge 6$ sites |
| $(0, 5)$ | $(6, 15/8)$ | $1.090091$ | even $L \ge 6$ sites |
| $(0, 4)$ | $(6, 19/8)$ | $0.356788$ | even $L \ge 6$ sites |
| $(0, 15/4)$ | $(6, 21/8)$ | $0.122143$ | even $L \ge 6$ sites |
| $(1/2, 6)$ | $(6, 13/8)$ | $1.765751$ | even $L \ge 6$ sites |
| $(1/2, 5)$ | $(6, 15/8)$ | $1.039917$ | even $L \ge 6$ sites |
| $(1/2, 9/2)$ | $(6, 2)$ | $0.672376$ | even $L \ge 6$ sites |
| $(1/2, 4)$ | $(6, 19/8)$ | $0.275637$ | even $L \ge 6$ sites |
| $(2, 6)$ | $(6, 3/2)$ | $1.603317$ | even $L \ge 6$ sites |
| $(2, 5)$ | $(6, 7/4)$ | $0.828385$ | even $L \ge 6$ sites |
| $(2, 9/2)$ | $(6, 2)$ | $0.400725$ | even $L \ge 6$ sites |
| $(2, 17/4)$ | $(6, 9/4)$ | $0.103044$ | even $L \ge 6$ sites |
| $(3, 7)$ | $(6, 11/8)$ | $2.245554$ | even $L \ge 6$ sites |
| $(3, 6)$ | $(6, 3/2)$ | $1.449585$ | even $L \ge 6$ sites |
| $(3, 5)$ | $(6, 7/4)$ | $0.582995$ | even $L \ge 6$ sites |
| $(3, 19/4)$ | $(6, 15/8)$ | $0.314301$ | even $L \ge 6$ sites |

## Model

The Hamiltonian on a periodic ring of $L$ spin-1 sites ($d = 3$, periodic boundary conditions
$L + 1 \equiv 1$) is

```math
H_L = \sum_{j=1}^L \big(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\big)
  + D \sum_{j=1}^L (S_j^z)^2,
\qquad \Delta \ge 0,\quad D > 0.
```

Ring lengths $L$ and the seed length $n_0$ count sites. This family generalizes
`code/models/spin1_largeD/` ($\Delta = 1$) across the $(\Delta, D)$ phase diagram.

## Reflection positivity

In the physical Cartesian basis of `SpinOne.S` (`G α = i S^α` real antisymmetric, no basis change
and no internal reflection $F = I_3$),

```math
-h = G_0 \otimes G_0 + G_1 \otimes G_1 + (\sqrt{\Delta}\, G_2) \otimes (\sqrt{\Delta}\, G_2),
\qquad o = D (S^z)^2 = D\,\mathrm{diag}(1, 1, 0),
```

which is formalized directly in Lean 4 as `Leaderboard.Models.SpinOneXXZLargeD.model` with
`hamiltonian_eq` proving exact equality with the physical XXZ-$D$ ring Hamiltonian for all
$\Delta \ge 0$.

For Julia computation in the $S^z$ eigenbasis ($m = +1, 0, -1$) using `Spins.integer_spin_one()`
(`xp` $= \sqrt{2} S^x$, `ap` $= \sqrt{2} i S^y$, `sz` $= S^z$) and the real symmetric involution
$R = \mathrm{antidiag}(1, -1, 1)$,

```math
-h = \Delta\,\mathrm{sz} \otimes R\,\mathrm{sz}\,R
  + \tfrac{1}{2}\,\mathrm{xp} \otimes R\,\mathrm{xp}\,R
  + \tfrac{1}{2}\,\mathrm{ap} \otimes R\,\mathrm{ap}\,R,
\qquad R o R = o,
```

verified in exact rational arithmetic by `SpinOneXXZLargeD.rp_data` (at $\Delta = 0$, the `sz`
factor drops out). The exact Gaussian-integer frame identity `SpinOneXXZLargeD.cartesian_frame`
proves unitary equivalence with the Cartesian basis of Lean 4.

## Seeds and certified bounds

Each certificate combines the complete verified spectrum of the $6$-site ring ($3^6 = 729$ states)
with verified sparse Rayleigh–Ritz lower bounds on $Z_{12}(\beta_0)$ and $Z_{12}(2\beta_0)$
across charge sectors $|S^z| \le 3$ (keeping 20 levels per block at $S^z = 0$, 12 at $S^z = 1$,
and 6 at $S^z = 2, 3$), with a $10^{-8}$ defect pad. All bounds below are rounded down.

| $\Delta$ | $D$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Chain $\Delta_L >$ | Lean $\Delta_L >$ | $\Delta_{12}$ (Ritz) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $6$ | $13/8$ | $0.0056477495$ | $0.0218932457$ | $1.807528$ | $1.805578$ | $1.807493$ | $4.1773$ |
| $0$ | $5$ | $15/8$ | $0.0149802332$ | $0.0494332788$ | $1.090091$ | $1.089246$ | $1.090061$ | $3.2144$ |
| $0$ | $4$ | $19/8$ | $0.0483874417$ | $0.1228212504$ | $0.356788$ | $0.356455$ | $0.356764$ | $2.2706$ |
| $0$ | $15/4$ | $21/8$ | $0.0681270837$ | $0.1578792270$ | $0.122143$ | $0.121993$ | $0.122122$ | $2.0395$ |
| $1/2$ | $6$ | $13/8$ | $0.0063835748$ | $0.0232047049$ | $1.765751$ | $1.763801$ | $1.765716$ | $4.1781$ |
| $1/2$ | $5$ | $15/8$ | $0.0171911595$ | $0.0533229011$ | $1.039917$ | $1.039072$ | $1.039887$ | $3.2158$ |
| $1/2$ | $9/2$ | $2$ | $0.0294876390$ | $0.0882443247$ | $0.672376$ | $0.671584$ | $0.672348$ | $2.7412$ |
| $1/2$ | $4$ | $19/8$ | $0.0563558495$ | $0.1366027664$ | $0.275637$ | $0.275304$ | $0.275614$ | $2.2731$ |
| $2$ | $6$ | $3/2$ | $0.0092052889$ | $0.0362532146$ | $1.603317$ | $1.601205$ | $1.603279$ | $4.1649$ |
| $2$ | $5$ | $7/4$ | $0.0267973880$ | $0.0813310854$ | $0.828385$ | $0.827480$ | $0.828353$ | $3.1925$ |
| $2$ | $9/2$ | $2$ | $0.0502114042$ | $0.1261826040$ | $0.400725$ | $0.400329$ | $0.400697$ | $2.7091$ |
| $2$ | $17/4$ | $9/4$ | $0.0724078863$ | $0.1610559679$ | $0.103044$ | $0.102956$ | $0.103020$ | $2.4682$ |
| $3$ | $7$ | $11/8$ | $0.0050757726$ | $0.0188629334$ | $2.245554$ | $2.243250$ | $2.245513$ | $5.1225$ |
| $3$ | $6$ | $3/2$ | $0.0131065695$ | $0.0440388119$ | $1.449585$ | $1.448529$ | $1.449547$ | $4.1290$ |
| $3$ | $5$ | $7/4$ | $0.0414707459$ | $0.1103189765$ | $0.582995$ | $0.582542$ | $0.582963$ | $3.1241$ |
| $3$ | $19/4$ | $15/8$ | $0.0581962472$ | $0.1415602524$ | $0.314301$ | $0.313879$ | $0.314271$ | $2.8685$ |

Lean 4 records live in `Leaderboard.Records.SpinOneXXZLargeD` (`Delta_0_D_6` through
`Delta_3_D_19_4`).

## Reproduce

Run from the repository root with Julia 1.12 and `OPENBLAS_NUM_THREADS=1`:

```sh
# Regenerate all 16 certificates and L = 12 partial Ritz spectra (~2 min 55 s, ~1.5 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_xxz_largeD/certify.jl

# Fast verification of exact RP, L = 6 spectra, stored L = 12 Ritz hashes, seeds, and bounds (~38 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_xxz_largeD/check.jl

# Full replay including fresh L = 12 sparse Rayleigh-Ritz solves (~2 min 32 s, ~1.6 GB RAM):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_xxz_largeD/check.jl --full

# Unit and regression tests (26/26 pass, ~27 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_xxz_largeD/test/runtests.jl
```

## What is rigorous

- **Exact algebra:** the Gaussian-integer Cartesian-to-$S^z$ frame identity (`cartesian_frame`)
  and exact reflected RP factorization (`rp_data`) are verified in exact arithmetic.
- **Spectral enclosures:** $L = 6$ complete spectra use `CertifiedGaps.VerifiedSpectra` (exact
  block construction, IEEE binary64 + BLAS residual/orthogonality verification with a priori
  $\gamma_n$ rounding bounds, Weyl/polar-factor enclosures, and interval $\log Z$ summation).
  $L = 12$ partition-function lower bounds use `CertifiedGaps.RitzBounds` (verified Rayleigh–Ritz
  eigenvalue upper bounds across $|S^z| \le 3$; omitting $|S^z| \ge 4$ strictly lowers $Z_{12}$
  and remains a valid lower bound on $\log Z_{12}$, combined via the exact coupling identity).
- **Doubling recurrence and Lean 4 proofs:** the rational chain and interval bounds use
  `CertifiedGaps.Recurrence` and `IntervalArithmetic`; `Leaderboard.Models.SpinOneXXZLargeD`,
  `Leaderboard.Chains.SpinOneXXZLargeD`, and `Leaderboard.Records.SpinOneXXZLargeD` prove every
  seeded theorem directly in the physical Cartesian basis using only standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostics:** `scripts/scan.jl` is a diagnostic script not used in the
  certificate chain.

## Layout

- `IDEAS.md`: route analysis memo and outcome summary.
- `README.md`: this summary.
- `src/SpinOneXXZLargeD.jl`: `RingModel`, exact RP data, `cartesian_frame`, and 16-point driver.
- `certify.jl`: generates `results/certificate_Delta*_D*_n6.json`,
  `results/partial_Delta*_L12.json`, and `results/summary.json`.
- `check.jl`: verifies all 16 certificates (`--full` replays fresh $L = 12$ sparse Ritz solves).
- `scripts/scan.jl`: diagnostic scan script.
- `test/runtests.jl`: unit tests for frame change, exact RP, Cartesian vs $S^z$ spectrum match,
  large-$D$ asymptotics, and verified $L = 6$ dimensions.
- `results/`: symlink to `../../../data/models/spin1_xxz_largeD/`, holding all 16 certificates,
  partial spectra, and `summary.json`.
