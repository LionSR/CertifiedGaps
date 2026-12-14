# Frustrated two-leg transverse-field Ising ladder

This module certifies uniform spectral gaps and unique ground states for the periodic frustrated
two-leg transverse-field Ising ladder with cross-plaquette diagonal coupling $J_\times \in [-1, 1]$
at 18 parameter points spanning $`J_\times \in \{-1, -1/2, -1/4, 1/2, 1\}`$ (including both rank-1
reflection-positivity endpoints $J_\times = \pm 1$) for every even ring length $L \ge 4$ rungs
($N = 2L \ge 8$ spins). Each certificate is produced by
`CertifiedGaps.GapCertificates.certify_point` from complete verified 4-rung and 8-rung spectra in
the exact rational Hadamard frame, and every point has a companion physical-basis Lean 4 theorem in
`Leaderboard.Records.FrustratedTwoLegIsing`. Route analysis: [`IDEAS.md`](IDEAS.md).

| $(J_\times, g)$ | seed $(n_0 \text{ rungs}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| 18 points across $`J_\times \in \{-1, -1/2, -1/4, 1/2, 1\}`$ | $`(4,\; 11/16\text{ to }17/8)`$ | $0.128468$ ($`J_\times = -1/4, g = 9/4`$) to $2.742075$ ($`J_\times = -1, g = 5`$) | every even $L \ge 4$ rungs |

## Model

Each unit cell is a two-spin rung ($d = 4$, $N = 2L$ spins). In Pauli normalization on a periodic
ring of $L$ rungs,

```math
H_L = -\sum_{j=1}^L \Bigl[
  Z_{1,j} Z_{1,j+1} + Z_{2,j} Z_{2,j+1}
  + J_\times\,(Z_{1,j} Z_{2,j+1} + Z_{2,j} Z_{1,j+1})
  + Z_{1,j} Z_{2,j}
\Bigr] - g \sum_{j=1}^L (X_{1,j} + X_{2,j}).
```

Lengths $L$ and $n_0$ count two-spin rungs, and the $L = 2$ ring retains both periodic inter-rung
bonds per the core convention. At $J_\times = 0$ this reduces to `two_leg_tfim`. For $J_\times < 0$,
the antiferromagnetic diagonal couplings frustrate the ferromagnetic leg and rung bonds, enhancing
the paramagnetic gap near $J_\times = -1/2$ before softening the staggered-rung mode as
$J_\times \to -1$; for $J_\times > 0$, ferromagnetic diagonals reinforce the ladder ordering and
shift the critical transverse field upward.

For block diagonalization, conjugating every rung by the exact rational orthogonal involution
$`W = \frac{1}{2}(H \otimes H)`$ with
$`H = \bigl(\begin{smallmatrix}1 & 1 \\ 1 & -1\end{smallmatrix}\bigr)`$
(`HAD4` in `src/FrustratedTwoLegTFIM.jl`) swaps $X \leftrightarrow Z$ and yields `hadamard_model`,
with bond
$`h_{\mathrm{had}} = -(X_1 \otimes X_1 + X_2 \otimes X_2 + J_\times(X_1 \otimes X_2 + X_2 \otimes X_1))`$
and on-site term $`o_{\mathrm{had}} = -X_1 X_2 - g(Z_1 + Z_2)`$. There the global $`\mathbb{Z}_2`$
spin-flip parity is diagonal (`charge = [0, 1, 1, 0]`, `modulus = 2`), alongside leg exchange
`SWAP4` and trivial lattice reflection `ID4`. `frame_identity` verifies the exact orthogonal frame
equivalence over `Rational{BigInt}` via `RingModels.is_frame_change`, splitting the 8-rung ring
($4^8 = 65{,}536$ states) into 20 real symmetric blocks of maximum dimension 2,102.

## Reflection positivity

In the unrotated physical $Z$-basis (zero shift, trivial internal reflection $F = I_4$), the bond
satisfies the exact rank-2 rational identity for every $|J_\times| \le 1$:

```math
-h_{\mathrm{phys}} = \frac{1 + J_\times}{2}\,(Z_1 + Z_2) \otimes (Z_1 + Z_2)
                   + \frac{1 - J_\times}{2}\,(Z_1 - Z_2) \otimes (Z_1 - Z_2),
```

with real symmetric factors $C_\pm = Z_1 \pm Z_2$, nonnegative weights $(1 \pm J_\times)/2 \ge 0$
(rank 1 at the endpoints $J_\times = \pm 1$), and real symmetric on-site term
$`o_{\mathrm{phys}} = -Z_1 Z_2 - g(X_1 + X_2)`$. In the Hadamard frame the identical rank-2
factorization holds with factors $X_1 \pm X_2$. Both identities are verified over `Rational{BigInt}`
by `RingModels.verify_rp` in `certify.jl`, `check.jl`, and `test/runtests.jl`. In Lean 4,
`Leaderboard.Models.FrustratedTwoLegIsing` defines the physical-basis `RPRing` directly with no
frame change and proves `bondMatrix_eq` and `oc_eq` for all $-1 \le J_\times \le 1$.

## Seeds and certified bounds

Every point uses $n_0 = 4$ rungs ($L = 4, 8$; $N = 8, 16$ spins) with complete verified spectra in
the Hadamard frame (eigenvalue radii at most $1.12 \times 10^{-7}$ across all 18 points). The
headline interval bounds are `interval_bound_decimal` rounded down to 6 decimals; exact rational
defects (`seed.eps_s`, `seed.eps_t`) and doubling chains are stored in
`results/certificate_Jx<Jx>_g<g>.json`.

| $J_\times$ | $g$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Lean 4 bound $\Delta_L >$ | 8-rung ED gap |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $-1$ | $5$ | $3/4$ | $0.036227292899615$ | $0.032683317210891$ | $2.742075$ | $2.742000$ | $6.9391$ |
| $-1$ | $4$ | $15/16$ | $0.079388613804650$ | $0.043715655589449$ | $1.444920$ | $1.444861$ | $4.8901$ |
| $-1$ | $7/2$ | $9/8$ | $0.129781357358294$ | $0.043743907234660$ | $0.743872$ | $0.743823$ | $3.8467$ |
| $-1$ | $13/4$ | $5/4$ | $0.169743625781050$ | $0.045659162534378$ | $0.331464$ | $0.331419$ | $3.3166$ |
| $-1/2$ | $4$ | $1$ | $0.024433492844675$ | $0.022312697685482$ | $2.477803$ | $2.477747$ | $6.1281$ |
| $-1/2$ | $3$ | $21/16$ | $0.061466572316751$ | $0.035568727929704$ | $1.254275$ | $1.254233$ | $4.1531$ |
| $-1/2$ | $5/2$ | $25/16$ | $0.107386828440234$ | $0.050487674057836$ | $0.647436$ | $0.647400$ | $3.1692$ |
| $-1/2$ | $9/4$ | $29/16$ | $0.151805422872010$ | $0.049738808949323$ | $0.320334$ | $0.320303$ | $2.6783$ |
| $-1/4$ | $4$ | $17/16$ | $0.018214793607381$ | $0.017760079086049$ | $2.593606$ | $2.593553$ | $5.4516$ |
| $-1/4$ | $3$ | $11/8$ | $0.052807909984241$ | $0.038563135888709$ | $1.258478$ | $1.258437$ | $3.4157$ |
| $-1/4$ | $5/2$ | $7/4$ | $0.111165824338475$ | $0.049693810171370$ | $0.559967$ | $0.559935$ | $2.3800$ |
| $-1/4$ | $9/4$ | $17/8$ | $0.176963848092011$ | $0.051734812237805$ | $0.128468$ | $0.128441$ | $1.8533$ |
| $1/2$ | $5$ | $13/16$ | $0.046530885310473$ | $0.040808910846218$ | $2.202042$ | $2.201973$ | $5.4903$ |
| $1/2$ | $9/2$ | $15/16$ | $0.078091112348185$ | $0.047924631145501$ | $1.422269$ | $1.422210$ | $4.4260$ |
| $1/2$ | $4$ | $9/8$ | $0.139625912456068$ | $0.059308552065457$ | $0.567747$ | $0.567697$ | $3.3451$ |
| $1$ | $6$ | $11/16$ | $0.065185328109272$ | $0.042763632063241$ | $2.222626$ | $2.222545$ | $6.2810$ |
| $1$ | $11/2$ | $3/4$ | $0.096913675116039$ | $0.058070207237608$ | $1.412138$ | $1.412064$ | $5.2063$ |
| $1$ | $5$ | $15/16$ | $0.160753812208921$ | $0.051395569529545$ | $0.506483$ | $0.506423$ | $4.1167$ |

The points $(J_\times, g) = (-1, 3)$, $(-1/2, 2)$, $(1/2, 15/4)$, and $(1, 9/2)$ lie outside the
$n_0 = 4$ admissibility boundary in the floating-point scan. Every certified point above also has a
14-step Lean 4 doubling theorem in `Leaderboard.Records.FrustratedTwoLegIsing` proved directly in
the physical $Z$-basis.

## Reproduce

From the repository root, using Julia 1.12 in the shared core environment with
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/frustrated_two_leg_tfim/certify.jl       # 34 m 6 s
julia --project=code/julia code/models/frustrated_two_leg_tfim/check.jl         # 25 s (fast)
julia --project=code/julia code/models/frustrated_two_leg_tfim/check.jl --full  # 31 m 44 s
julia --project=code/julia code/models/frustrated_two_leg_tfim/test/runtests.jl # 24 s (47 tests)
julia --project=code/julia code/models/frustrated_two_leg_tfim/scripts/scan.jl  # diagnostic scan
```

Measured wall times are on a shared 2-core ARM Linux machine with single-threaded OpenBLAS.

## What is rigorous

- **Exact arithmetic (`Rational{BigInt}`):** the Hadamard frame change `HAD4`, its orthogonality
  and involution identities, `RingModels.is_frame_change`, both the physical and Hadamard rank-2
  reflection-positivity identities (`RingModels.verify_rp`), the lattice reflection `ID4`, the
  exact rational doubling chain, and the Lean 4 14-step rational chains (`decide +kernel`).
- **IEEE binary64 + BLAS rounding model & interval arithmetic:** every block of the 4- and 8-rung
  rings is real symmetric (`ring_blocks` with $`\mathbb{Z}_2`$ parity charge, `SWAP4`, momentum,
  and reflection) and enclosed by `CertifiedGaps.VerifiedSpectra.verified_eigen` under IEEE binary64
  round-to-nearest with gradual underflow and a priori $\gamma_{N+8}$ Frobenius dot-product bounds
  (valid for any summation order and FMA), followed by Ostrowski/polar-factor and Weyl bounds,
  exact block multiplicities summing to $4^L$, interval-arithmetic $\log Z$, and outward-rounded
  `certified_gap_bound`.
- **Fast vs. full verification:** `check.jl` re-verifies source hashes (`SOURCES`), stored model,
  params, both exact RP identities, frame equivalence, exact chain, and interval bound.
  `check.jl --full` additionally recomputes all 4- and 8-rung verified spectra from scratch and
  requires the fresh defect enclosures not to exceed the stored ones.
- **Floating-point only (not used in any proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  8-rung ED reference gaps in the table, and the negative $n_0 = 4$ scan results.

## Layout

Stored certificates live in
[`data/models/frustrated_two_leg_tfim/`](../../../data/models/frustrated_two_leg_tfim/); this
directory's `results/` is a relative symlink to that canonical directory.

- `src/FrustratedTwoLegTFIM.jl`: physical and Hadamard exact rational `RingModel` constructors,
  exact rank-2 RP certificates, `frame_identity`, certificate path helper, and pinned `SOURCES`.
- `src/points.jl`: the 18-point table `POINTS` (kept outside `SOURCES`).
- `certify.jl`, `check.jl`: core `certify_point` generator and `check_point` fast/`--full` checker.
- `scripts/scan.jl`: floating-point $n_0 = 4$ diagnostic scan.
- `test/runtests.jl`: exact frame/RP unit tests and small-ring spectrum cross-checks.
- `IDEAS.md`: route analysis and outcome memo.
- `results/certificate_Jx<Jx>_g<g>.json`: 18 core-format gap certificates.

No file is hash-pinned by working-tree path outside `metadata.source_sha256` (`SOURCES`).
