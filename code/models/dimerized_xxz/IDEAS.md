# Dimerized spin-1/2 XXZ chain: route analysis

We want to certify uniform spectral gaps for the periodic dimerized spin-1/2 XXZ chain,

```math
H_L = \sum_{j=1}^{2L} \left[1 + (-1)^j \delta\right]
  \left(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\right),
\qquad \Delta \ge 0,\quad \delta \in (0, 1),
```

written as a periodic ring of $L$ strong two-spin cells ($N = 2L$ spins, intra-cell bond
$1 + \delta$, inter-cell bond $1 - \delta$), matching the convention of
`code/models/dimerized_heisenberg/` ($\Delta = 1$).

## Why this model

Varying the XXZ anisotropy $\Delta \ge 0$ away from the isotropic point $\Delta = 1$ sweeps across
two distinct physical regimes of the dimerized spin-Peierls phase diagram:

- **Easy-plane ($\Delta < 1$, e.g. $\Delta = 0, 1/2$):** At $\Delta = 0$ (dimerized XX / SSH
  chain), the model maps to free fermions with exact gap $\Delta_{\mathrm{exact}} = 2\delta$ for
  all $\delta > 0$. For $0 < \Delta < 1$, the chain is a genuinely interacting gapped dimer phase
  for every $\delta > 0$.
- **Easy-axis ($\Delta > 1$, e.g. $\Delta = 2, 3$):** The dimerized singlet phase ($\delta > \delta_c$)
  competes against a doubly degenerate Néel Ising-ordered phase ($\delta < \delta_c$) across a
  2D Ising critical line $\delta_c(\Delta) > 0$ (for example, $\delta_c(2) \approx 0.14$,
  $\delta_c(3) \approx 0.30$).

## Exact reflection positivity via intra-cell sublattice rotation

Following `CertifiedGaps.Models.DimerizedHeisenberg`, rotating the second spin of every two-spin
cell by $R = 2i S^y = e^{i\pi S^y}$ (`cellRot = I ⊗ R`) turns every XXZ bond into
$-(S^x \otimes S^x + (iS^y) \otimes (iS^y) + \Delta\, S^z \otimes S^z)$. In this rotated frame,
with local cell dimension $d = 4$, real spin-1/2 factors $P = (S^x, iS^y, S^z)$, weights
$w = (1, 1, \Delta)$ (nonnegative for all $\Delta \ge 0$), and internal cell reflection
$F = \mathrm{cellSwap}$:

```math
-h_{\mathrm{rot}} = (1 - \delta) \sum_{\alpha=1}^3 w_\alpha\, (I \otimes P_\alpha) \otimes F (I \otimes P_\alpha) F,
\qquad o_{\mathrm{rot}} = -(1 + \delta) \sum_{\alpha=1}^3 w_\alpha\, (P_\alpha \otimes P_\alpha),
```

which is exact rational reflected RP (`F o_rot F = o_rot`) for every $\Delta \ge 0$ and
$\delta \in (-1, 1)$.

## Symmetries and scaling

In the two-spin rotated cell basis $(|\uparrow\uparrow\rangle, |\uparrow\downarrow\rangle,
|\downarrow\uparrow\rangle, |\downarrow\downarrow\rangle)$:

- Conserved $U(1)$ physical $S^z$ charge: `charge = [0, 1, -1, 0]`, `modulus = 0`.
- Charge-reversing spin flip: `flip = X ⊗ X`.
- Lattice reflection preserving the charge: `reflection = (X ⊗ X) * cellSwap`, making every
  momentum block real symmetric.

| Ring length $L$ cells ($N$ spins) | Hilbert space $4^L$ | Max real block dim | Dense `verified_eigen` cost |
|---:|---:|---:|---|
| 4 (8 spins) | 256 | $\le 14$ | $< 0.05$ s |
| 6 (12 spins) | 4,096 | $\le 65$ | $< 0.1$ s |
| 8 (16 spins) | 65,536 | $\le 480$ | $\sim 2$ s, $< 300$ MB |
| 12 (24 spins) | 16,777,216 | $\sim 110,000$ | dense infeasible; Ritz $\sim 4$ min/pt |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 4$ ($L = 4, 8$ cells = 8, 16 spins)
Because the max real block dimension at $L = 8$ cells is under $500$, complete verified spectra
(`GapCertificates.certify_point`) run in only a few seconds per parameter point with negligible
memory ($< 1$ GB), giving uncoupled enclosures of both $P_{\mathrm{s}}(4, \beta_0)$ and
$P_\tau(8, \beta_0)$ with zero coupling penalty, covering every even $L \ge 4$ cells ($N \ge 8$
spins, $4 \mid N$), and directly matching physical-frame Lean 4 `Record.Seeded` theorems at
$L_0 = n_0 = 4$.

### Route 2: Coupled half-length Ritz seeds at $n_0 = 6$ ($L = 6$ complete + $L = 12$ sparse Ritz)
Same block structure as `dimerized_heisenberg`, costing several minutes and $\sim 2$ GB per point
with a coupled thermal defect penalty; only needed if pushing very close to $\delta_c(\Delta)$
where $n_0 = 4$ fails.

## Chosen route

Use **Route 1** (complete verified spectra at $n_0 = 4$ cells via `GapCertificates.certify_point`)
to certify a clean 2D grid of $(\Delta, \delta)$ across easy-plane ($\Delta = 1/2$) and easy-axis
($\Delta = 2, 3$) anisotropies (excluding $\Delta = 1$, which is `dimerized_heisenberg`), and
formalize the entire family and every certified point directly in the **physical frame** in Lean 4
(`Leaderboard.Models.DimerizedXXZ`, `Leaderboard.Chains.DimerizedXXZ`,
`Leaderboard.Records.DimerizedXXZ`).

## Outcome

**Succeeded via Route 1 (complete verified spectra at $n_0 = 4$ cells) + physical-frame Lean 4
formalization.** Twelve genuinely interacting parameter points across easy-plane ($\Delta = 1/2$)
and easy-axis ($\Delta = 2, 3$) anisotropies were certified at $n_0 = 4$ cells ($L = 4, 8$ cells,
i.e. $8$ and $16$ spins; max eigenvalue radius $7.80 \times 10^{-9}$), covering every even
$L \ge 4$ cells ($N \ge 8$ spins):

- $\Delta = 1/2$: $\delta \in \{4/5, 3/5, 1/2, 2/5, 3/10\}$ ($\Delta_L \ge 0.801244, 0.511328,
  0.373237, 0.233523, 0.080851$);
- $\Delta = 2$: $\delta \in \{4/5, 3/5, 1/2, 2/5\}$ ($\Delta_L \ge 1.072772, 0.635362, 0.422312,
  0.202833$);
- $\Delta = 3$: $\delta \in \{4/5, 3/5, 1/2\}$ ($\Delta_L \ge 0.938844, 0.400016, 0.122302$).

All 12 certificates generated in 4 m 29 s (1.43 GB peak RSS), verified by `check.jl` (26.0 s),
`check.jl --full` (4 m 21 s, 1.38 GB peak RSS), `test/runtests.jl` (65/65, 39.6 s), and
formalized directly in the physical frame in Lean 4 (`Leaderboard.Models.DimerizedXXZ`,
`Leaderboard.Chains.DimerizedXXZ`, `Leaderboard.Records.DimerizedXXZ`). Smaller dimerizations
($\delta = 1/4$ at $\Delta = 1/2$, $\delta = 3/10$ at $\Delta = 2$, $\delta = 2/5$ at $\Delta = 3$)
fail at $n_0 = 4$ and would require Route 2 ($n_0 = 6$ coupled Ritz).
