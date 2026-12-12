# Two-leg Ising ladder in transverse and longitudinal fields: route analysis

We want to certify uniform spectral gaps for the periodic two-leg Ising ladder in both transverse
and longitudinal fields,

```math
H_L = -\sum_{j=1}^L \big(Z_{j,1} Z_{j+1,1} + Z_{j,2} Z_{j+1,2} + Z_{j,1} Z_{j,2}\big)
  - g \sum_{j=1}^L (X_{j,1} + X_{j,2})
  - h \sum_{j=1}^L (Z_{j,1} + Z_{j,2}),
\qquad g \ge 0,\quad h > 0,
```

with Pauli operators $X, Z$ and periodic boundary conditions $L + 1 \equiv 1$ on rings of $L$
two-spin rungs ($N = 2L$ spins, local cell dimension $d = 4$).

## Physics and motivation

This model generalizes both `code/models/two_leg_tfim/` ($h = 0$, paramagnetic phase $g > g_c
\approx 1.832$) and `code/models/tfim_longitudinal/` (the single-leg Ising chain in transverse
and longitudinal fields). Adding a longitudinal field $h > 0$ explicitly breaks the $\mathbb{Z}_2$
spin-flip symmetry, opening a unique gapped ground state throughout the entire ferromagnetic
ordered regime $0 \le g < g_c$ (confining domain-wall kinks into discrete meson excitations,
with gap $\Delta \approx 2h + 6$ in the small-$g$ limit on the ladder, where flipping one spin
breaks three ferromagnetic bonds of strength $1$ plus $2h$) as well as strengthening the gap near
and above the $h = 0$ critical point $g_c \approx 1.832$.

## Exact reflection positivity in the physical basis

In the physical $Z$ basis, with no basis change and trivial internal cell reflection $F = I_4$,

```math
-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2,
\qquad o = -Z_1 Z_2 - g(X_1 + X_2) - h(Z_1 + Z_2),
```

where $Z_1 = Z \otimes I_2$, $Z_2 = I_2 \otimes Z$, $X_1 = X \otimes I_2$, and
$X_2 = I_2 \otimes X$. Both bond factors are exact real symmetric integer matrices and $o$ is
real symmetric, giving exact reflection positivity for all $g, h \in \mathbb{R}$.

## Symmetries and scaling

Because $h \ne 0$ breaks spin-flip parity $X_1 X_2$, the remaining exact symmetries are
translation along the ladder, leg exchange `swap_matrix(2)` (commuting $\mathbb{Z}_2$ on-site
symmetry), and lattice reflection (`reflection = I_4`, making every momentum block real
symmetric).

| Ring length $L$ rungs ($N$ spins) | Hilbert space $4^L$ | Max real block dim | Cost |
|---:|---:|---:|---|
| 2 (4 spins) | 16 | $\le 6$ | $< 0.01$ s |
| 4 (8 spins) | 256 | $\le 32$ | $< 0.02$ s |
| 6 (12 spins) | 4,096 | $\le 260$ | $< 0.3$ s |
| 8 (16 spins) | 65,536 | $\le 2,250$ | dense $\sim 20$ s; Ritz $\sim 2$ s |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$ rungs = 8, 16 spins)
Complete verified spectra of $L = 4$ and $L = 8$ rungs via `GapCertificates.certify_point` (no
coupling penalty, covering every even $L \ge 4$ rungs = $N \ge 8$ spins). With leg exchange and
lattice reflection, the largest real block at $L = 8$ has dimension $\le 2,250$, so each point
runs in ~20–30 s within $< 1$ GB RAM.

### Route 2: Complete verified spectra at $n_0 = 2$ rungs ($L = 2, 4$)
Runs in $< 0.1$ s and covers every even $L \ge 2$ rungs, but the doubled leg bonds at $L = 2$
restrict admissibility to very large $g$ or $h$.

### Route 3: Coupled half-length Ritz seeds at $n_0 = 4$ or odd $n_0 = 5$
Since $n_0 = 4$ complete spectra already run in ~20–30 s per point with zero coupling penalty,
Route 1 is strictly tighter at $n_0 = 4$ (and gives a clean $L_0 = 4$ bound).

## Chosen route

Screen Route 1 (complete verified $n_0 = 4$ rung spectra) across a 2D $(g, h)$ grid spanning the
ferromagnetic confined regime ($g = 1/2, 1, 3/2$), the critical neighborhood ($g = 2$), and the
paramagnetic regime ($g = 3$), for longitudinal fields $h \in \{1/4, 1/2, 1\}$. Certify 12–15
points via `GapCertificates.certify_point` and formalize the entire family and every point in
Lean 4 (`Leaderboard.Models.TwoLegIsingLongitudinal`,
`Leaderboard.Chains.TwoLegIsingLongitudinal`, `Leaderboard.Records.TwoLegIsingLongitudinal`).

## Outcome

Because $h \ne 0$ breaks spin-flip parity, dense $L = 8$ diagonalization took ~160 s per point,
whereas switching to **coupled half-length $n_0 = 4$ Ritz seeds** (complete verified $L = 4$
spectra plus sparse Rayleigh–Ritz lower bounds on $Z_8$ with 24/12 levels across all symmetry
blocks) ran in **~2–4 s per point** while preserving nearly identical bounds (for example
$\Delta_L \ge 6.067450$ vs $6.2426$ at $g = 1/2, h = 1$). Eighteen parameter points were
certified across the ferromagnetic confined ($g = 1/2, 1, 3/2$), near-critical ($g = 2$), and
paramagnetic ($g = 3$) regimes and formalized directly in the physical $Z$ basis in Lean 4
(`Leaderboard.Models.TwoLegIsingLongitudinal`, `Chains.TwoLegIsingLongitudinal`,
`Records.TwoLegIsingLongitudinal`), covering every even $L \ge 4$ rungs ($N \ge 8$ spins). Full
certification ran in 1 m 49 s and full `--full` Ritz replay in 1 m 21 s (~1.49 GB peak RSS).
