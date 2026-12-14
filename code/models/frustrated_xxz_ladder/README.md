# Frustrated two-leg spin-1/2 XXZ ladder

This module certifies uniform spectral gaps and unique ground states for the periodic frustrated
two-leg spin-1/2 XXZ ladder with cross-plaquette diagonal exchange $J_\times \in \{1/2, 1\}$ and
anisotropy $\Delta \in \{0, 1/2, 2, 3\}$ at 25 parameter points for every even ring length
$L \ge 4$ rungs ($N = 2L \ge 8$ spins). Each certificate is produced by
`CertifiedGaps.GapCertificates.certify_point` from complete verified 4-rung and 8-rung spectra in
the unrotated physical $S^z$ basis, and every point has a companion physical-basis Lean 4 theorem
in `Leaderboard.Records.FrustratedXXZLadder`. Route analysis: [`IDEAS.md`](IDEAS.md).

| $(J_\times, \Delta, J_\perp)$ | seed $(n_0 \text{ rungs}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| 13 points at $`J_\times = 1/2`$, $`\Delta \in \{0, 1/2, 2, 3\}`$ | $`(4,\; 7/4\text{ to }55/8)`$ | $0.045657$ to $1.009253$ | every even $L \ge 4$ rungs |
| 12 points at $`J_\times = 1`$, $`\Delta \in \{0, 1/2, 2, 3\}`$ | $`(4,\; 7\text{ to }12)`$ | $0.300676$ to $1.983966$ | every even $L \ge 4$ rungs |

## Model

Each unit cell is a two-spin rung ($d = 4$, $N = 2L$ spins). On a periodic ring of $L$ rungs with
$`\mathbf{S} = \frac{1}{2}\boldsymbol{\sigma}`$ and
$`h^{\mathrm{XXZ}}_{a,b}(\Delta) = S_a^x S_b^x + S_a^y S_b^y + \Delta\, S_a^z S_b^z`$,

```math
H_L = \sum_{j=1}^L \Bigl[
  h^{\mathrm{XXZ}}_{(1,j),(1,j+1)}(\Delta) + h^{\mathrm{XXZ}}_{(2,j),(2,j+1)}(\Delta)
  + J_\times\bigl(h^{\mathrm{XXZ}}_{(1,j),(2,j+1)}(\Delta)
                  + h^{\mathrm{XXZ}}_{(2,j),(1,j+1)}(\Delta)\bigr)
  + J_\perp\, h^{\mathrm{XXZ}}_{(1,j),(2,j)}(\Delta)
\Bigr].
```

Lengths $L$ and $n_0$ count rungs, and the $L = 2$ ring retains both periodic inter-rung bonds.
Writing $G^y = i S^y$ gives $S_a^y S_b^y = -G_a^y G_b^y$, so both the inter-rung bond and the
on-site rung term are exact real rational symmetric matrices in the physical $S^z$ basis
(`ladder_model` in `src/FrustratedXXZLadder.jl`) with zero frame change. Total rung magnetization
`charge = [2, 0, 0, -2]`, global spin flip `FLIP4 = X ⊗ X`, leg exchange `SWAP4`, rung
translations, and trivial lattice reflection `ID4` split the 8-rung ring ($4^8 = 65{,}536$ states)
into 91 real symmetric blocks of maximum dimension 715.

At $J_\times = 1/2$, rung singlets and triplets hybridize strongly across the non-integrable
frustrated ladder. On the composite-spin line $J_\times = 1$, rung singlets remain exact local
eigenstates for every $\Delta$, so the product rung-singlet state is an exact ground state above
the first-order transition to the spin-1 XXZ chain (between $J_\perp = 3/2$ and $J_\perp = 7/4$ for
all four anisotropies $\Delta \in \{0, 1/2, 2, 3\}$).

## Reflection positivity

In the unrotated physical $S^z$ basis (zero shift), let $U = 2i S^y = 2 G^y$ and
$F = U \otimes U$ (`F_REFL`). Because $U^\top = -U$ and $U^2 = -I_2$, $F$ is a real symmetric
involution ($F^\top = F$, $F^2 = I_4$) satisfying $F S_a^x F = -S_a^x$, $F G_{y,a} F = +G_{y,a}$,
and $F S_a^z F = -S_a^z$ on each leg $a \in \{1, 2\}$. Thus $F o F = o$, and for every
$|J_\times| \le 1$ and $\Delta \ge 0$,

```math
-h_{\mathrm{bond}}
  = \frac{1 + J_\times}{2}\bigl(
      C_{x,+} \otimes F C_{x,+} F + C_{y,+} \otimes F C_{y,+} F
      + \Delta\, C_{z,+} \otimes F C_{z,+} F
    \bigr)
  + \frac{1 - J_\times}{2}\bigl(
      C_{x,-} \otimes F C_{x,-} F + C_{y,-} \otimes F C_{y,-} F
      + \Delta\, C_{z,-} \otimes F C_{z,-} F
    \bigr),
```

with real symmetric $C_{x,\pm} = S_1^x \pm S_2^x$, $C_{z,\pm} = S_1^z \pm S_2^z$, and real
antisymmetric $C_{y,\pm} = G_{y,1} \pm G_{y,2}$ (rank 3 at $J_\times = 1$, dropping $z$ terms at
$\Delta = 0$). `RingModels.verify_rp` verifies this identity over `Rational{BigInt}` in
`certify.jl`, `check.jl`, and `test/runtests.jl`. In Lean 4,
`Leaderboard.Models.FrustratedXXZLadder` defines the physical-basis `RPRing` directly with
`refl = rotY ⊗ₖ rotY` and proves `bondMatrix_eq` and `oc_eq` for all $-1 \le J_\times \le 1$ and
$0 \le \Delta$.

## Seeds and certified bounds

Every point uses $n_0 = 4$ rungs ($L = 4, 8$; $N = 8, 16$ spins) with complete verified spectra
(eigenvalue radii at most $4.57 \times 10^{-9}$ across all 25 points). Headline interval bounds are
`interval_bound_decimal` rounded down to 6 decimals; exact rational defects and doubling chains live
in `results/certificate_Jx<Jx>_D<Δ>_Jp<Jperp>.json`.

| $J_\times$ | $\Delta$ | $J_\perp$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval bound $\Delta_L \ge$ | Lean 4 bound $\Delta_L >$ | 8-rung ED gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/2$ | $0$ | $4$ | $4$ | $2.019 \times 10^{-2}$ | $1.929 \times 10^{-2}$ | $0.664379$ | $0.664365$ | $1.5326$ |
| $1/2$ | $0$ | $3$ | $5$ | $5.904 \times 10^{-2}$ | $3.937 \times 10^{-2}$ | $0.327791$ | $0.327780$ | $1.0438$ |
| $1/2$ | $0$ | $5/2$ | $6$ | $1.171 \times 10^{-1}$ | $5.016 \times 10^{-2}$ | $0.153167$ | $0.153157$ | $0.8029$ |
| $1/2$ | $0$ | $9/4$ | $55/8$ | $1.748 \times 10^{-1}$ | $5.053 \times 10^{-2}$ | $0.045657$ | $0.045648$ | $0.6840$ |
| $1/2$ | $1/2$ | $3$ | $29/8$ | $1.938 \times 10^{-2}$ | $1.466 \times 10^{-2}$ | $0.774283$ | $0.774268$ | $1.7867$ |
| $1/2$ | $1/2$ | $5/2$ | $4$ | $4.041 \times 10^{-2}$ | $2.945 \times 10^{-2}$ | $0.508509$ | $0.508495$ | $1.4191$ |
| $1/2$ | $1/2$ | $2$ | $19/4$ | $1.043 \times 10^{-1}$ | $4.778 \times 10^{-2}$ | $0.223479$ | $0.223467$ | $1.0540$ |
| $1/2$ | $2$ | $3$ | $19/8$ | $3.746 \times 10^{-2}$ | $3.039 \times 10^{-2}$ | $0.871898$ | $0.871874$ | $2.0319$ |
| $1/2$ | $2$ | $5/2$ | $11/4$ | $7.644 \times 10^{-2}$ | $4.716 \times 10^{-2}$ | $0.493854$ | $0.493833$ | $1.5387$ |
| $1/2$ | $2$ | $9/4$ | $25/8$ | $1.176 \times 10^{-1}$ | $5.054 \times 10^{-2}$ | $0.291486$ | $0.291468$ | $1.2934$ |
| $1/2$ | $3$ | $4$ | $7/4$ | $4.729 \times 10^{-2}$ | $4.183 \times 10^{-2}$ | $1.009253$ | $1.009221$ | $2.5175$ |
| $1/2$ | $3$ | $7/2$ | $2$ | $7.826 \times 10^{-2}$ | $5.327 \times 10^{-2}$ | $0.642920$ | $0.642892$ | $2.0205$ |
| $1/2$ | $3$ | $3$ | $5/2$ | $1.423 \times 10^{-1}$ | $5.629 \times 10^{-2}$ | $0.252974$ | $0.252952$ | $1.5255$ |
| $1$ | $0$ | $5/2$ | $10$ | $7.583 \times 10^{-9}$ | $1.194 \times 10^{-4}$ | $0.826624$ | $0.826618$ | $1.2500$ |
| $1$ | $0$ | $2$ | $12$ | $3.134 \times 10^{-6}$ | $2.006 \times 10^{-4}$ | $0.645355$ | $0.645351$ | $1.0000$ |
| $1$ | $0$ | $7/4$ | $12$ | $1.274 \times 10^{-2}$ | $1.041 \times 10^{-3}$ | $0.300676$ | $0.300671$ | $0.8750$ |
| $1$ | $1/2$ | $5/2$ | $9$ | $6.354 \times 10^{-9}$ | $1.533 \times 10^{-6}$ | $1.402320$ | $1.402314$ | $1.8750$ |
| $1$ | $1/2$ | $2$ | $10$ | $1.899 \times 10^{-7}$ | $1.095 \times 10^{-5}$ | $1.065213$ | $1.065207$ | $1.5000$ |
| $1$ | $1/2$ | $7/4$ | $12$ | $1.768 \times 10^{-4}$ | $1.019 \times 10^{-5}$ | $0.659814$ | $0.659809$ | $1.2400$ |
| $1$ | $2$ | $5/2$ | $7$ | $7.222 \times 10^{-9}$ | $4.308 \times 10^{-7}$ | $1.983966$ | $1.983958$ | $2.5000$ |
| $1$ | $2$ | $2$ | $9$ | $8.012 \times 10^{-9}$ | $2.760 \times 10^{-7}$ | $1.592274$ | $1.592267$ | $2.0000$ |
| $1$ | $2$ | $7/4$ | $12$ | $2.023 \times 10^{-6}$ | $5.189 \times 10^{-8}$ | $1.033724$ | $1.033719$ | $1.7500$ |
| $1$ | $3$ | $5/2$ | $7$ | $9.846 \times 10^{-9}$ | $4.411 \times 10^{-7}$ | $1.980417$ | $1.980409$ | $2.5000$ |
| $1$ | $3$ | $2$ | $9$ | $1.126 \times 10^{-8}$ | $2.886 \times 10^{-7}$ | $1.587039$ | $1.587033$ | $2.0000$ |
| $1$ | $3$ | $7/4$ | $12$ | $8.639 \times 10^{-6}$ | $6.866 \times 10^{-8}$ | $0.913502$ | $0.913498$ | $1.7500$ |

Every point has a companion 14-step Lean 4 theorem in `Leaderboard.Records.FrustratedXXZLadder`
proved directly in the physical $S^z$ basis. At $J_\times = 1/2$, the next points down
($J_\perp = 2$ for $\Delta = 0, 2$; $J_\perp = 7/4$ for $\Delta = 1/2$; $J_\perp = 5/2$ for
$\Delta = 3$) fail at $n_0 = 4$. At $J_\times = 1$, $J_\perp = 3/2$ has already crossed the
first-order rung-singlet transition for all four anisotropies.

## Reproduce

From the repository root, using Julia 1.12 in the shared core environment with
`export OPENBLAS_NUM_THREADS=1`:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/frustrated_xxz_ladder/certify.jl       # 4 m 4 s (25 pts)
julia --project=code/julia code/models/frustrated_xxz_ladder/check.jl         # 30 s (fast)
julia --project=code/julia code/models/frustrated_xxz_ladder/check.jl --full  # 3 m 31 s
julia --project=code/julia code/models/frustrated_xxz_ladder/test/runtests.jl # 28 s (42 tests)
julia --project=code/julia code/models/frustrated_xxz_ladder/scripts/scan.jl  # 2 m 35 s (36 pts)
```

Measured wall times are on a shared 2-core ARM Linux machine with single-threaded OpenBLAS.

## What is rigorous

- **Exact arithmetic (`Rational{BigInt}`):** the cell reflection `F_REFL`, its symmetry and
  involution identities, `F_REFL * o * F_REFL == o`, the reflected RP identity
  (`RingModels.verify_rp`), the conserved $U(1)$ charge, spin flip, leg swap, and lattice
  reflection symmetries, the exact rational doubling chain, and the Lean 4 14-step chains
  (`decide +kernel`).
- **IEEE binary64 + BLAS rounding model & interval arithmetic:** every block of the 4- and 8-rung
  rings is real symmetric (91 blocks at $L = 8$, max dim 715) and enclosed by
  `CertifiedGaps.VerifiedSpectra.verified_eigen` under IEEE binary64 round-to-nearest with gradual
  underflow and a priori $\gamma_{N+8}$ Frobenius dot-product bounds (valid for any summation order
  and FMA), followed by Ostrowski/polar-factor and Weyl bounds, exact multiplicities summing to
  $4^L$, interval-arithmetic $\log Z$, and outward-rounded `certified_gap_bound`.
- **Fast vs. full verification:** `check.jl` re-verifies source hashes (`SOURCES`), stored model,
  params, exact reflected RP identity, exact chain, and interval bound. `check.jl --full`
  recomputes all 4- and 8-rung verified spectra from scratch and requires fresh defect enclosures
  not to exceed the stored ones.
- **Floating-point only (not used in any proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  8-rung ED reference gaps in the table, and the negative $n_0 = 4$ scan points.

## Layout

Stored certificates live in
[`data/models/frustrated_xxz_ladder/`](../../../data/models/frustrated_xxz_ladder/); this
directory's `results/` is a relative symlink to that canonical directory.

- `src/FrustratedXXZLadder.jl`: physical-basis exact rational `RingModel` constructor, reflected RP
  certificate (`F_REFL`), certificate path helper, and pinned `SOURCES`.
- `src/points.jl`: the 25-point table `POINTS` (kept outside `SOURCES`).
- `certify.jl`, `check.jl`: core `certify_point` generator and `check_point` fast/`--full` checker.
- `scripts/scan.jl`: floating-point $n_0 = 4$ diagnostic scan.
- `test/runtests.jl`: exact reflection/RP unit tests and small-ring spectrum cross-checks against
  independent dense spin-1/2 ED.
- `IDEAS.md`: route analysis and outcome memo.
- `results/certificate_Jx<Jx>_D<Δ>_Jp<Jperp>.json`: 25 core-format gap certificates.

No file is hash-pinned by working-tree path outside `metadata.source_sha256` (`SOURCES`).
