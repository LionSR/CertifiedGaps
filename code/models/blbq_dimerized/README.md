# Dimerized spin-1 bilinear–biquadratic chain

This module certifies uniform spectral gaps and unique ground states for the periodic dimerized
spin-1 bilinear–biquadratic (BLBQ) chain across the Haldane ($\lambda = 1/4, 1/2$), critical
Takhtajan–Babujian ($\lambda = 1$), and spontaneously dimerized ($\lambda = 2$) regimes at 15
parameter points for every even ring length $L \ge 2$ two-spin cells ($N = 2L \ge 4$ spins,
$4 \mid N$). Each certificate is produced by `CertifiedGaps.GapCertificates.certify_point` from
complete verified 2-cell and 4-cell spectra in the real Cartesian spin-1 basis, and every point has
a companion Cartesian-basis Lean 4 theorem in `Leaderboard.Records.SpinOneBLBQDimerized`. Route
analysis: [`IDEAS.md`](IDEAS.md).

| $(\lambda, \delta)$ | seed $(n_0 \text{ cells}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| 15 points across $`\lambda \in \{1/4, 1/2, 1, 2\}`$ | $`(2,\; 9/16\text{ to }17/8)`$ | $0.104304$ ($`\lambda = 1, \delta = 3/5`$) to $5.987891$ ($`\lambda = 2, \delta = 9/10`$) | every even $L \ge 2$ cells |

## Model

Each unit cell is a strong two-spin dimer ($d = 9$, $N = 2L$ spins). On a periodic ring of $L$
cells with $\lambda \ge 0$ and $0 < \delta < 1$,

```math
H_L = \sum_{j=1}^L \Bigl[
  (1 + \delta)\,h^{\mathrm{BLBQ}}_{2j-1,2j}(\lambda)
  + (1 - \delta)\,h^{\mathrm{BLBQ}}_{2j,2j+1}(\lambda)
\Bigr], \qquad
h^{\mathrm{BLBQ}}_{a,b}(\lambda) = \mathbf{S}_a \cdot \mathbf{S}_b
  - \lambda\,(\mathbf{S}_a \cdot \mathbf{S}_b)^2.
```

Lengths $L$ and $n_0$ count two-spin cells ($N = 2L$ spins), and the $L = 2$ cell ring retains both
periodic inter-cell bonds. In the standard angle convention
$`\cos\theta\,(\mathbf{S}\cdot\mathbf{S}) + \sin\theta\,(\mathbf{S}\cdot\mathbf{S})^2`$,
$\lambda = -\tan\theta \ge 0$ spans the Haldane phase ($0 \le \lambda < 1$), the critical
Takhtajan–Babujian point ($\lambda = 1$, $\theta = -\pi/4$), and the spontaneously dimerized phase
($\lambda > 1$).

In the real Cartesian basis $\{|x\rangle, |y\rangle, |z\rangle\}$ with real antisymmetric
generators $G_\alpha = i S^\alpha$ (`dimer_model` in `src/BLBQDimerized.jl`), both the on-site
dimer term $o = (1 + \delta) h^{\mathrm{BLBQ}}(\lambda)$ and the inter-cell bond are exact real
rational symmetric matrices with zero frame change. The Cartan $`\mathbb{Z}_2`$ parities
$P_z = \mathrm{diag}(-1, -1, 1)$ (`charge` mod 2) and $P_x = \mathrm{diag}(1, -1, -1)$
(`symmetries = [PX_CELL]`), cell translations, and lattice reflection `SWAP9` split the 4-cell
($9^4 = 6{,}561$-dimensional) Hamiltonian into 12 real symmetric blocks of maximum dimension 435.

## Reflection positivity

In the real Cartesian basis (zero frame change, zero constant shift), the single-bond BLBQ
interaction satisfies $\mathbf{S}_1 \cdot \mathbf{S}_2 = -\sum_\alpha G_\alpha \otimes G_\alpha$
and $(\mathbf{S}_1 \cdot \mathbf{S}_2)^2 = I_9 + K_9$, yielding the exact 10-factor real rational
identity for every $\lambda \ge 0$:

```math
-h^{\mathrm{BLBQ}}(\lambda)
  = \Bigl(1 + \frac{\lambda}{2}\Bigr)\sum_{\alpha=1}^3 G_\alpha \otimes G_\alpha
  + \lambda \sum_{a=1}^3 E_{aa} \otimes E_{aa}
  + \frac{\lambda}{2}\sum_{a<b} (E_{ab} + E_{ba}) \otimes (E_{ab} + E_{ba})
  + \lambda\, I_3 \otimes I_3.
```

With internal cell reflection $F = \mathrm{SWAP}_9$ ($F^\top = F$, $F^2 = I_9$), $F o F = o$, and
lifting each factor $A$ to $I_3 \otimes A$ satisfies $F (I_3 \otimes A) F = A \otimes I_3$, giving
an exact 10-factor reflected RP certificate for every $\lambda \ge 0$ and $0 \le \delta < 1$.
`RingModels.verify_rp` verifies this identity over `Rational{BigInt}` in `certify.jl`, `check.jl`,
and `test/runtests.jl`. In Lean 4, `Leaderboard.Models.SpinOneBLBQDimerized` defines this
Cartesian-basis `RPRing` directly with `refl = cellSwap` and proves `oc_eq` and `bondMatrix_eq`
for all $0 \le \lambda$ and $\delta \le 1$.

## Seeds and certified bounds

Every point uses $n_0 = 2$ cells ($L = 2, 4$ cells; $N = 4, 8$ spins) with complete verified
spectra (eigenvalue radii at most $3.94 \times 10^{-9}$ across all 15 points). Headline interval
bounds are `interval_bound_decimal` rounded down to 6 decimals; exact rational defects and doubling
chains live in `results/certificate_lam<λ>_d<δ>.json`.

| $\lambda$ | $\delta$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Lean 4 bound $\Delta_L >$ | 8-spin ED gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/4$ | $9/10$ | $17/8$ | $0.022384232150297$ | $0.020768369316968$ | $1.206192$ | $1.206165$ | $3.1710$ |
| $1/4$ | $4/5$ | $2$ | $0.088697401080948$ | $0.046952906576037$ | $0.613783$ | $0.613755$ | $2.8339$ |
| $1/4$ | $3/4$ | $33/16$ | $0.144220722384651$ | $0.049046345212513$ | $0.320743$ | $0.320716$ | $2.6626$ |
| $1/2$ | $9/10$ | $25/16$ | $0.014703231392491$ | $0.014543193209723$ | $1.902078$ | $1.902042$ | $4.5788$ |
| $1/2$ | $4/5$ | $23/16$ | $0.058182285385525$ | $0.039001827432922$ | $1.150610$ | $1.150571$ | $4.1481$ |
| $1/2$ | $3/4$ | $23/16$ | $0.093523031723194$ | $0.048156156625423$ | $0.812556$ | $0.812517$ | $3.9289$ |
| $1/2$ | $7/10$ | $3/2$ | $0.143213716442888$ | $0.046766669988918$ | $0.457416$ | $0.457378$ | $3.7071$ |
| $1$ | $9/10$ | $17/16$ | $0.009821982933984$ | $0.007747834325981$ | $3.286286$ | $3.286233$ | $7.3941$ |
| $1$ | $4/5$ | $15/16$ | $0.037964373135025$ | $0.030351991009133$ | $2.200165$ | $2.200106$ | $6.7752$ |
| $1$ | $7/10$ | $15/16$ | $0.092627828332618$ | $0.046638838483586$ | $1.268040$ | $1.267980$ | $6.1408$ |
| $1$ | $3/5$ | $1$ | $0.187037854057329$ | $0.050286260349896$ | $0.104304$ | $0.104248$ | $5.4881$ |
| $2$ | $9/10$ | $5/8$ | $0.006978047187555$ | $0.006830474855860$ | $5.987891$ | $5.987802$ | $13.0241$ |
| $2$ | $4/5$ | $9/16$ | $0.027837276411685$ | $0.024784011965101$ | $4.178551$ | $4.178451$ | $12.0269$ |
| $2$ | $7/10$ | $9/16$ | $0.069264267778705$ | $0.038690138296045$ | $2.696733$ | $2.696633$ | $11.0031$ |
| $2$ | $3/5$ | $9/16$ | $0.135498702541513$ | $0.061527783860334$ | $1.180407$ | $1.180307$ | $9.9458$ |

The next $1/20$ step down on every slice ($\delta = 7/10$ at $\lambda = 1/4$, $\delta = 13/20$ at
$\lambda = 1/2$, $\delta = 11/20$ at $\lambda = 1, 2$) lies outside the $n_0 = 2$ admissibility
boundary. Every point above has a companion 14-step Lean 4 theorem in
`Leaderboard.Records.SpinOneBLBQDimerized`.

The generator uses rational defect caps that enclose both the original and independent spectral runs. The caps preserve the stated Lean seed assumptions and every displayed interval bound.

## Reproduce

From the repository root, using Julia 1.12 in the shared core environment with
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/blbq_dimerized/certify.jl       # 1 m 32 s (15 pts)
julia --project=code/julia code/models/blbq_dimerized/check.jl         # 54 s (fast)
julia --project=code/julia code/models/blbq_dimerized/check.jl --full  # 1 m 19 s
julia --project=code/julia code/models/blbq_dimerized/test/runtests.jl # 35 s (37 tests)
julia --project=code/julia code/models/blbq_dimerized/scripts/scan.jl  # 55 s (25 pts)
```

Measured wall times are on a shared 2-core ARM Linux machine with single-threaded OpenBLAS.

## What is rigorous

- **Exact arithmetic (`Rational{BigInt}`):** the 10-factor Cartesian BLBQ bond identity, the cell
  reflection `SWAP9`, `SWAP9 * o * SWAP9 == o`, the reflected RP identity (`RingModels.verify_rp`),
  the Cartan $`\mathbb{Z}_2`$ symmetries `PZ_CHARGE` and `PX_CELL`, the exact rational doubling
  chain, and the Lean 4 14-step chains (`decide +kernel`).
- **IEEE binary64 + BLAS rounding model & interval arithmetic:** every block of the 2- and 4-cell
  rings is real symmetric (12 blocks at $L = 4$, max dim 435) and enclosed by
  `CertifiedGaps.VerifiedSpectra.verified_eigen` under IEEE binary64 round-to-nearest with gradual
  underflow and a priori $\gamma_{N+8}$ Frobenius dot-product bounds (valid for any summation order
  and FMA), followed by Ostrowski/polar-factor and Weyl bounds, exact multiplicities summing to
  $9^L$, interval-arithmetic $\log Z$, and outward-rounded `certified_gap_bound`.
- **Fast vs. full verification:** `check.jl` re-verifies source hashes (`SOURCES`), stored model,
  params, exact reflected RP identity, exact chain, and interval bound. `check.jl --full`
  recomputes all 2- and 4-cell verified spectra from scratch and requires fresh defect enclosures
  not to exceed the stored ones.
- **Floating-point only (not used in any proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  8-spin ED reference gaps in the table, and the negative $n_0 = 2$ scan points.

## Layout

Stored certificates live in
[`data/models/blbq_dimerized/`](../../../data/models/blbq_dimerized/); this directory's `results/`
is a relative symlink to that canonical directory.

- `src/BLBQDimerized.jl`: Cartesian-basis exact rational `RingModel` constructor, 10-factor
  reflected RP certificate (`SWAP9`), certificate path helper, and pinned `SOURCES`.
- `src/points.jl`: the 15-point table `POINTS` (kept outside `SOURCES`).
- `certify.jl`, `check.jl`: core `certify_point` generator and `check_point` fast/`--full` checker.
- `scripts/scan.jl`: floating-point $n_0 = 2$ diagnostic scan.
- `test/runtests.jl`: exact RP/bond-spectrum unit tests and 4-spin spectrum cross-checks against
  independent dense $S^z$-basis ED.
- `IDEAS.md`: route analysis and outcome memo.
- `results/certificate_lam<λ>_d<δ>.json`: 15 core-format gap certificates.

No file is hash-pinned by working-tree path outside `metadata.source_sha256` (`SOURCES`).
