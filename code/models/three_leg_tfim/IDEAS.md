# Three-leg transverse-field Ising ladder: route analysis

We want to certify uniform spectral gaps for the periodic three-leg transverse-field Ising ladder,

```math
H_L = -\sum_{j=1}^L \sum_{a=1}^3 Z_{j,a} Z_{j+1,a}
  - \sum_{j=1}^L \big(Z_{j,1} Z_{j,2} + Z_{j,2} Z_{j,3}\big)
  - g \sum_{j=1}^L \sum_{a=1}^3 X_{j,a},
\qquad g > 0,
```

with open three-spin rungs ($d = 2^3 = 8$ per unit cell, so $L$ and $n_0$ count rungs and
$N = 3L$ spins).

## Why this model

This model forms the natural quasi-1D dimensional bridge between:

- the 1D transverse-field Ising chain (`code/models/tfim_free_fermions/`, $g_c = 1$),
- the 2-leg TFIM ladder (`code/models/two_leg_tfim/`, $g_c \approx 1.832$), and
- the 2D square-lattice TFIM (`code/models/square_tfim/`, $g_c \approx 3.044$).

The open three-leg TFIM ladder has a paramagnetic-to-ferromagnetic 2D Ising transition near
$g_c \approx 2.26$. In the paramagnetic phase ($g > g_c$), it has a unique ground state and a
finite spectral gap approaching $\Delta(g) \approx 2g$ at large $g$.

## Exact reflection positivity in the physical basis

Each three-spin rung ($d = 8$) carries no basis change and no internal cell reflection ($F = I$).
In the physical $Z$ basis,

```math
-h_{\mathrm{bond}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2 + Z_3 \otimes Z_3,
\qquad o = -(Z_1 Z_2 + Z_2 Z_3) - g(X_1 + X_2 + X_3),
```

where $Z_1 = Z \otimes I \otimes I$, $Z_2 = I \otimes Z \otimes I$, and
$Z_3 = I \otimes I \otimes Z$ are real diagonal (symmetric) integer matrices, and $o$ is real
symmetric. This matches `CertifiedGaps.Models.TwoLegIsing` directly and gives a 25-line Lean 4
`RPRing (Fin 2 × Fin 2 × Fin 2) (Fin 3)` with zero basis change.

## Symmetries and scaling

In the physical $Z$ basis (no Hadamard rotation needed, avoiding the irrational $2^{-3/2}$ factor
of $H^{\otimes 3}$):

- Global spin-flip parity `PARITY_X = X ⊗ X ⊗ X` (exact signed permutation `s ↦ 7 - s`) and leg
  reflection `LEG_REFLECT` swapping leg 1 and leg 3 (`(s1, s2, s3) ↦ (s3, s2, s1)`) are exact
  commuting on-site $\mathbb{Z}_2$ symmetries (`symmetries = [PARITY_X, LEG_REFLECT]`).
- Lattice reflection along the legs has trivial on-site map (`reflection = I₈`), making every
  momentum block real symmetric.

| Ring length $L$ rungs ($N$ spins) | Hilbert space $8^L$ | Max real block dim | Cost |
|---:|---:|---:|---|
| 2 (6 spins) | 64 | $\le 12$ | $< 0.05$ s |
| 4 (12 spins) | 4,096 | $\le 280$ | $< 0.5$ s |
| 6 (18 spins) | 262,144 | $\le 11,500$ | dense heavy; Ritz $\sim 20$ s |
| 8 (24 spins) | 16,777,216 | $\sim 270,000$ | $> 3.5$ GB RAM (exceeds worker cap) |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 2$ rungs ($L = 2, 4$ rungs = 6, 12 spins)
Complete verified spectra of $L = 2$ ($d^2 = 64$) and $L = 4$ ($d^4 = 4,096$, max real block dim
$\le 280$) run in under 2 seconds per parameter point within $< 400$ MB RAM, with zero coupling
penalty. Covers every even $L \ge 2$ rungs ($N = 3L \ge 6$ spins, $6 \mid N$) and pairs directly
with `Leaderboard.RPRing.seeded` at $L_0 = n_0 = 2$ (remembering that at $L = 2$ the periodic
ring retains both parallel leg bonds, as in `two_leg_tfim` and `square_tfim`).

### Route 2: Coupled half-length Ritz seeds at $n_0 = 4$ rungs ($L = 4$ complete + $L = 8$ sparse Ritz)
The 8-rung ring has $8^8 = 2^{24} = 16,777,216$ states (same size as the 12-rung 2-leg ladder in
`two_leg_tfim`, which peaked at 4.2 GB RAM and ~38 min per point). Exceeds our 3.5 GB worker
memory limit.

### Route 3: Spatial transfer-operator lifting from $L = 2, 4$ (as in `spin1_largeD` Stage 2)
Because $n_0 = 2$ is even, $X_\beta$ squaring and the exact coupling identity can lift a seed from
$n_0 = 2$ to $n_0 = 4$ ($L \ge 4$) using only the $L = 2, 4$ spectra if needed, though this
introduces a coupling penalty at $n_0 = 4$ and can only improve points already admissible or near
admissible at $n_0 = 2$.

## Chosen route

Screen $g \in [3, 10]$ at $n_0 = 2$ (Route 1, complete verified $L = 2, 4$ spectra) and check
whether Route 3 (transfer squaring $n_0 = 2 \to 4$) sharpens any points. Certify the admissible
parameter points via `GapCertificates.certify_point` and formalize the entire family and every
certified point in Lean 4 (`Leaderboard.Models.ThreeLegIsing`, `Leaderboard.Chains.ThreeLegIsing`,
`Leaderboard.Records.ThreeLegIsing`).

## Outcome

Screening Route 1 ($n_0 = 2$ rungs, $L = 2, 4$) showed that only $g \ge 8$ is admissible because
the $2$-rung periodic ring doubles every leg bond ($g = 6$ fails at all $\beta_0$). Switching to
an **odd coupled half-length seed** at $n_0 = 3$ rungs ($L = 3$ complete verified spectrum plus
$L = 6$ sparse Rayleigh–Ritz lower bounds, $9$ and $18$ spins; 24 real blocks, max dimension
$11,116$, ~1.4 GB RAM) both removes the $L = 2$ doubled-bond artifact and stays well inside the
3.5 GB worker memory budget.

Moreover, for every $g \ge 0$, the spatial transfer operator of the first-order Trotter slice
factors as $T_M = A^\dagger A \succeq 0$ (entrywise nonnegative $1 - \tau o$ for
$0 \le \tau \le 1/2$ plus outer-product expansion of the diagonal $Z_a \otimes Z_a$ bonds),
giving a clean self-contained Lean 4 proof of `HasSpatialMomentBoundsAll` in
`Leaderboard.Models.ThreeLegIsing` without modifying `code/lean/`.

Six parameter points were certified and formalized end-to-end in Lean 4 covering every even
$L \ge 4$ rungs ($N = 3L \ge 12$ spins): $g = 10$ ($\Delta_L \ge 6.179754$), $g = 8$
($\ge 3.854949$), $g = 7$ ($\ge 2.703906$), $g = 6$ ($\ge 1.507062$), $g = 11/2$ ($\ge 0.831789$),
and $g = 21/4$ ($\ge 0.398610$). At $g = 5$, coupled $n_0 = 3$ seeds fail at all $\beta_0$.
