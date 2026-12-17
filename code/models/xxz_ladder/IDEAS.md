# Two-leg spin-1/2 XXZ ladder: route analysis

We want to certify uniform spectral gaps for the periodic two-leg spin-1/2 XXZ ladder,

```math
H_L = \sum_{j=1}^L \sum_{a=1}^2
  \big(S_{a,j}^x S_{a,j+1}^x + S_{a,j}^y S_{a,j+1}^y + \Delta\, S_{a,j}^z S_{a,j+1}^z\big)
  + J_\perp \sum_{j=1}^L
  \big(S_{1,j}^x S_{2,j}^x + S_{1,j}^y S_{2,j}^y + \Delta\, S_{1,j}^z S_{2,j}^z\big),
```

with $\Delta \ge 0$, $J_\perp > 0$, and periodic boundary conditions $L + 1 \equiv 1$ on rings of
$L$ rungs ($N = 2L$ spin-½ sites, cell dimension $d = 4$). This generalizes the isotropic
two-leg Heisenberg ladder (`code/models/heisenberg_ladder/`, $\Delta = 1$) across both the
easy-plane ($\Delta = 0$ XY ladder, $\Delta = 1/2$) and easy-axis ($\Delta = 2, 3$) regimes.

## Physics and phase structure

In the strong-rung limit ($J_\perp \gg 1$), the ground state is a product of rung singlets with
energy $E_0/L = -\frac{2 + \Delta}{4} J_\perp$. The lowest single-rung excitations are:

- the $S^z = \pm 1$ rung states with gap $\frac{1 + \Delta}{2} J_\perp$ (lowest for $\Delta < 1$),
- the $S^z = 0$ rung triplet with gap $J_\perp$ (lowest for $\Delta > 1$).

In the easy-plane regime ($0 \le \Delta < 1$), the rung-singlet phase is expected to extend down to
small $J_\perp > 0$ (with a Kosterlitz–Thouless or second-order transition depending on $\Delta$
and $J_\perp$). In the easy-axis regime ($\Delta > 1$), a 2D Ising transition separates a
two-fold-degenerate Néel phase at small $J_\perp$ from the unique gapped rung-singlet phase at
$J_\perp > J_{\perp,c}(\Delta)$ (for example $J_{\perp,c}(2) \approx 1.3$ and
$J_{\perp,c}(3) \approx 2.2$).

## Exact reflected reflection positivity in the leg-rotated frame

Rotating every leg-2 spin uniformly by $u = e^{i\pi S^y} = 2i S^y = 2A$ (where $X = S^x$,
$A = i S^y$, $Z = S^z$ are real) via $U_{\mathrm{rung}} = I_2 \otimes 2A$ leaves the leg bond
unchanged and maps the rung exchange to

```math
o = U_{\mathrm{rung}}\, J_\perp
    (X \otimes X - A \otimes A + \Delta\, Z \otimes Z)\, U_{\mathrm{rung}}^\top
  = -J_\perp (X \otimes X + A \otimes A + \Delta\, Z \otimes Z).
```

With the real symmetric involution $F = \sigma^y \otimes \sigma^y = -4 A \otimes A$ as the internal
cell reflection, we have $F(X \otimes I_2)F = -X \otimes I_2$, $F(A \otimes I_2)F = A \otimes I_2$,
and $F(Z \otimes I_2)F = -Z \otimes I_2$ (and identically on leg 2). Therefore

```math
-h_{\mathrm{leg}} = \sum_{a=1}^2 \big(
  X_a \otimes F X_a F + A_a \otimes F A_a F + \Delta\, Z_a \otimes F Z_a F
\big),
\qquad F o F = o,
```

which establishes exact reflected reflection positivity for every $\Delta \ge 0$ and every
$J_\perp \in \mathbb{R}$, with nonnegative rational weights $(1, 1, \Delta, 1, 1, \Delta)$ (for
$\Delta = 0$, the $Z_a$ factors carry zero weight and drop out cleanly).

## Symmetries and scaling

Because $U_{\mathrm{rung}}$ acts uniformly on every rung, all symmetries of the physical ladder
survive as translation-invariant symmetries of the rotated `RingModel`:

- Conserved $U(1)$ charge $S^z_{\mathrm{tot}}$ (`charge = [0, 1, -1, 0]` in the rotated frame),
- Charge-conjugation flip `flip = F` ($\pm S^z$ paired, $S^z = 0$ split by $F$-parity),
- On-site $\mathbb{Z}_2$ leg exchange `U_rung * swap * U_rungᵀ`,
- Lattice reflection along the legs (`reflection = I_4`, making every momentum block real
  symmetric).

| Ring length $L$ rungs ($N$ spins) | Hilbert space $4^L$ | Max real block | Complete spectrum |
|---:|---:|---:|---|
| 2 (4 spins) | 16 | $\le 4$ | $< 0.01$ s |
| 4 (8 spins) | 256 | $\le 14$ | $< 0.05$ s |
| 6 (12 spins) | 4,096 | $\le 62$ | $< 0.2$ s |
| 8 (16 spins) | 65,536 | $\le 480$ | $\sim 12\text{–}20$ s |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$ rungs = 8, 16 spins)
Complete verified spectra of $L = 4$ and $L = 8$ rungs via `GapCertificates.certify_point` run in
under 25 seconds per parameter point within $< 800$ MB RAM, with zero coupling penalty. Every point
covers every even $L \ge 4$ rungs ($N = 2L \ge 8$ spins) and connects directly to a physical-frame
Lean 4 `RPRing` theorem via the uniform rung conjugation `piTensor (fun _ ↦ rungU)` (which works
at every $L$, with no odd/even sublattice case split).

### Route 2: Complete verified spectra at $n_0 = 2$ rungs ($L = 2, 4$)
Only covers very large $J_\perp$ due to the doubled leg bonds at $L = 2$; $n_0 = 4$ is already
fast enough for a rich 2D grid across $(\Delta, J_\perp)$.

### Route 3: Coupled half-length Ritz seeds at $n_0 = 6$ ($L = 6$ complete + $L = 12$ Ritz)
$L = 12$ rungs ($N = 24$ spins, $4^{12} = 16,777,216$ states) with $U(1)$ + flip + leg exchange
has larger blocks and takes several minutes per point; unnecessary for establishing the initial
2D $(\Delta, J_\perp)$ grid, though a natural follow-up to push closer to $J_{\perp,c}(\Delta)$.

## Chosen route

Use **Route 1** (complete verified $n_0 = 4$ rung spectra via `GapCertificates.certify_point`)
across four anisotropy slices spanning both phases: $\Delta \in \{0, 1/2, 2, 3\}$ (XY ladder,
easy-plane XXZ ladder, and easy-axis XXZ ladders) and multiple $J_\perp$ values per slice,
paired with a physical-frame Lean 4 formalization of the seeded gap bootstrap (`Leaderboard.Models.XXZLadder`,
`Leaderboard.Chains.XXZLadder`, `Leaderboard.Records.XXZLadder`).

## Outcome

Route 1 (complete verified $n_0 = 4$ rung spectra, $L = 4, 8$ rungs = $8, 16$ spins) succeeded
cleanly across all four anisotropy slices $\Delta \in \{0, 1/2, 2, 3\}$. Sixteen parameter points
were certified (4 per slice, reaching the $n_0 = 4$ admissibility threshold on each slice:
$J_\perp = 17/4$ at $\Delta = 0$, $J_\perp = 3$ at $\Delta = 1/2$, $J_\perp = 15/4$ at
$\Delta = 2$, and $J_\perp = 11/2$ at $\Delta = 3$) and formalized directly for the physical
two-leg spin-1/2 XXZ ladder spectrum in `Leaderboard.Models.XXZLadder`,
`Leaderboard.Chains.XXZLadder`, and `Leaderboard.Records.XXZLadder`, covering every even
$L \ge 4$ rungs ($N \ge 8$ spins). Full certification ran in 2 m 42 s and full spectral replay
in 2 m 21 s (~1.3 GB peak RSS).
