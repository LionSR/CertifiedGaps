# Spin-1/2 XYZ chain in a staggered field

We certify a unique ground state and a uniform spectral gap for the periodic antiferromagnetic
spin-1/2 XYZ chain in a staggered longitudinal field across 12 parameter points at fixed
$(J_x, J_y) = (1, 1/2)$ spanning $J_z \in \{0, 1/2, 2, 3\}$, covering every even ring length
$L \ge 6$ sites. Every point has both a complete verified-spectrum computer certificate
(`n0 = 6`, $L = 6$ and $L = 12$ rings) and a physical-frame Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.XYZStaggeredField`.

| parameter $(J_x, J_y, J_z, h)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---|---|
| $(1, 1/2, 0, 1)$ | $(6, 29/4)$ | $0.364317634$ | even $L \ge 6$ sites |
| $(1, 1/2, 0, 3/4)$ | $(6, 17/2)$ | $0.166544990$ | even $L \ge 6$ sites |
| $(1, 1/2, 1/2, 1)$ | $(6, 11/2)$ | $0.679259866$ | even $L \ge 6$ sites |
| $(1, 1/2, 1/2, 3/4)$ | $(6, 6)$ | $0.460295656$ | even $L \ge 6$ sites |
| $(1, 1/2, 1/2, 1/2)$ | $(6, 27/4)$ | $0.221816673$ | even $L \ge 6$ sites |
| $(1, 1/2, 1/2, 3/8)$ | $(6, 13/2)$ | $0.027136279$ | even $L \ge 6$ sites |
| $(1, 1/2, 2, 1/2)$ | $(6, 15/4)$ | $1.122890839$ | even $L \ge 6$ sites |
| $(1, 1/2, 2, 1/4)$ | $(6, 4)$ | $0.633385208$ | even $L \ge 6$ sites |
| $(1, 1/2, 2, 1/8)$ | $(6, 6)$ | $0.184017807$ | even $L \ge 6$ sites |
| $(1, 1/2, 3, 1/2)$ | $(6, 3)$ | $1.734884535$ | even $L \ge 6$ sites |
| $(1, 1/2, 3, 1/4)$ | $(6, 7/2)$ | $0.892958450$ | even $L \ge 6$ sites |
| $(1, 1/2, 3, 1/8)$ | $(6, 11/2)$ | $0.340363967$ | even $L \ge 6$ sites |

## Model

On a periodic ring of $L$ spin-1/2 sites ($d = 2$, even $L$, lengths count sites):

```math
H_L = \sum_{j=1}^{L} \bigl(J_x S_j^x S_{j+1}^x + J_y S_j^y S_{j+1}^y + J_z S_j^z S_{j+1}^z\bigr)
    - h \sum_{j=1}^{L} (-1)^j S_j^z,
```

with $J_x, J_y, J_z \ge 0$ and $h \in \mathbb{R}$. Setting $J_x \ne J_y$ breaks continuous $U(1)$
spin-rotation symmetry down to discrete $\mathbb{Z}_2$ parity $P_z = \prod_j (2 S_j^z)$. Fixing
$(J_x, J_y) = (1, 1/2)$ probes both the transverse-dominant regime ($J_z = 0, 1/2 < J_x$, where
$h$ drives a transition out of the $x$-Néel phase) and the Ising-like $z$-Néel regime
($J_z = 2, 3 > J_x$, where a small staggered field $h$ lifts the two-fold $z$-Néel degeneracy).

## Reflection positivity

On an even ring, conjugating every odd site by the exact real orthogonal $\pi$-rotation about $y$,
$`U = 2i S^y = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}`$ ($U^T U = I_2$), sends
$(S^x, iS^y, S^z) \mapsto (-S^x, +iS^y, -S^z)$ and yields a translation-invariant single-site ring
($d = 2$, $F = I_2$, zero energy shift):

```math
-h^{\mathrm{rot}} = J_x (S^x \otimes S^x) + J_y (iS^y \otimes iS^y) + J_z (S^z \otimes S^z),
\qquad
o^{\mathrm{rot}} = -h S^z.
```

Because $S^x$, $iS^y$, and $S^z$ are real matrices and $o^{\mathrm{rot}}$ is real symmetric,
$-h^{\mathrm{rot}} = \sum_\alpha w_\alpha C_\alpha \otimes \overline{C_\alpha}$ holds with
nonnegative rational weights $w_\alpha \in \{J_x, J_y, J_z\}$ for all $J_x, J_y, J_z \ge 0$ and
all $h \in \mathbb{R}$. This identity is verified in exact rational arithmetic by `site_rp` via
`RingModels.verify_rp`, and the full even-ring unitary equivalence to the physical Hamiltonian is
proved in Lean 4 in `Leaderboard.Models.XYZStaggeredField` (`physicalHamiltonian_eq`,
`physicalSpectrum_eq`).

## Seeds and certified bounds

All 12 points use complete verified spectra of the 6-site ring ($64$ states, 8 real blocks, max
block dimension $8$) and 12-site ring ($4{,}096$ states, 14 real blocks using mod-2 $S^z$ parity,
translation, and site reflection $P = I_2$, max block dimension $180$, max eigenvalue enclosure
radius $1.14 \times 10^{-10}$). All bounds below are rounded down.

| $(J_x, J_y, J_z, h)$ | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound | exact chain | 12-site gap |
|---|---|---|---|---:|---:|---:|
| $(1, 1/2, 0, 1)$ | $(6, 29/4)$ | $0.0213091500$ | $0.0187288804$ | $0.364317634$ | $0.363880709$ | $0.7500$ |
| $(1, 1/2, 0, 3/4)$ | $(6, 17/2)$ | $0.0719637885$ | $0.0463117348$ | $0.166544990$ | $0.166358654$ | $0.5002$ |
| $(1, 1/2, 1/2, 1)$ | $(6, 11/2)$ | $0.0065876083$ | $0.0073126736$ | $0.679259866$ | $0.678683920$ | $1.2081$ |
| $(1, 1/2, 1/2, 3/4)$ | $(6, 6)$ | $0.0189972098$ | $0.0167095548$ | $0.460295656$ | $0.459767706$ | $0.9384$ |
| $(1, 1/2, 1/2, 1/2)$ | $(6, 27/4)$ | $0.0674247123$ | $0.0431763723$ | $0.221816673$ | $0.221582028$ | $0.6529$ |
| $(1, 1/2, 1/2, 3/8)$ | $(6, 13/2)$ | $0.1261875419$ | $0.1225504990$ | $0.027136279$ | $0.027105819$ | $0.4994$ |
| $(1, 1/2, 2, 1/2)$ | $(6, 15/4)$ | $0.0047504491$ | $0.0039187244$ | $1.122890839$ | $1.122046119$ | $2.0138$ |
| $(1, 1/2, 2, 1/4)$ | $(6, 4)$ | $0.0304840246$ | $0.0118868035$ | $0.633385208$ | $0.632593283$ | $1.6040$ |
| $(1, 1/2, 2, 1/8)$ | $(6, 6)$ | $0.1268414483$ | $0.0027566396$ | $0.184017807$ | $0.183885818$ | $1.2635$ |
| $(1, 1/2, 3, 1/2)$ | $(6, 3)$ | $0.0018809717$ | $0.0013308866$ | $1.734884535$ | $1.732772737$ | $2.9740$ |
| $(1, 1/2, 3, 1/4)$ | $(6, 7/2)$ | $0.0205519535$ | $0.0013471147$ | $0.892958450$ | $0.892053393$ | $2.5503$ |
| $(1, 1/2, 3, 1/8)$ | $(6, 11/2)$ | $0.0679373858$ | $0.0009183275$ | $0.340363967$ | $0.340075994$ | $1.4023$ |

## Reproduce

Run from the repository root with Julia 1.12 (`OPENBLAS_NUM_THREADS=1`):

```sh
# Regenerate all 12 certificates (48.2 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_staggered_field/certify.jl

# Fast verification of source hashes, RP identity, exact chains, and interval bounds (23.7 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_staggered_field/check.jl

# Full replay including fresh verified 6- and 12-site spectra (36.2 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_staggered_field/check.jl --full

# Unit and regression tests (~25 s)
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/xyz_staggered_field/test/runtests.jl
```

## What is rigorous

- **Exact reflection positivity:** verified in exact `Rational{BigInt}` arithmetic by `site_rp`
  and `RingModels.verify_rp`, and proved symbolically in Lean 4 in
  `Leaderboard.Models.XYZStaggeredField` (including unitary equivalence to the physical-frame
  Hamiltonian on every even ring).
- **Verified seed spectra and defects:** computed by `CertifiedGaps.VerifiedSpectra` under the
  IEEE binary64 rounding model (round-to-nearest, gradual underflow, and the standard $\gamma_n$
  dot-product bound for BLAS valid for any summation order and FMA), Weyl/Ostrowski perturbation
  enclosures, and outward-rounded `IntervalArithmetic` partition sums.
- **Doubling chains and bounds:** verified by both `CertifiedGaps.certified_gap_bound` (48-step
  interval arithmetic) and `CertifiedGaps.Recurrence.rational_gap_chain` (exact rationals), plus
  14-step Lean 4 kernel-checked `Record.Seeded` theorems in
  `Leaderboard.Records.XYZStaggeredField` using only the standard axioms (`propext`,
  `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostics only:** `scripts/scan.jl` and the 12-site numerical gaps listed for
  comparison are floating-point diagnostics, not certificates.

## Layout

- `IDEAS.md`: route analysis memo and outcome.
- `README.md`: this summary.
- `src/XYZStaggeredField.jl`: exact operators, sublattice rotation, `site_model`, `site_rp`, and
  `SOURCES` (hash-pinned in stored certificates).
- `src/points.jl`: certified parameter table (kept outside `SOURCES`).
- `certify.jl`: certificate generator (hash-pinned).
- `check.jl`: standalone fast and `--full` checker (hash-pinned).
- `scripts/scan.jl`: floating-point seed scan diagnostic.
- `test/runtests.jl`: unit and regression tests.
- `results/`: relative symlink to `../../../data/models/xyz_staggered_field/`.
