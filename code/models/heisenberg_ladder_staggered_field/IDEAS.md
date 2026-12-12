# Two-leg spin-1/2 Heisenberg ladder in a staggered field: route analysis

We want to certify uniform spectral gaps for the periodic two-leg spin-1/2 Heisenberg ladder in a
checkerboard staggered Néel field,

```math
H_L = \sum_{j=1}^L \sum_{a=1}^2 \mathbf{S}_{a,j} \cdot \mathbf{S}_{a,j+1}
  + J_\perp \sum_{j=1}^L \mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j}
  + h \sum_{j=1}^L (-1)^j \big(S_{1,j}^z - S_{2,j}^z\big),
\qquad J_\perp > 0,\quad h > 0,
```

on a periodic ring of $L$ two-spin rungs ($N = 2L$ spin-½ sites, cell dimension $d = 4$, periodic
boundary conditions $L + 1 \equiv 1$).

## Physics and motivation

At $h = 0$, the isotropic two-leg spin-1/2 Heisenberg ladder ($J_\perp = 1$) has a finite spin
gap $\Delta \approx 0.504$ with correlation length $\xi \approx 3.2$ rungs; at $n_0 = 4$ rungs
(`code/models/heisenberg_ladder/`), $h = 0$ seeds are only admissible down to
$J_\perp \approx 2.488$. Turning on a checkerboard staggered Néel field $h > 0$ (aligned with the
bipartite Néel sublattices of the ladder) directly couples to the staggered magnetization order
parameter, shortening the correlation length and opening a large, cleanly certifiable gap right
at $J_\perp = 1/2$, the isotropic point $J_\perp = 1$, and $J_\perp = 2$. In the large-$h$ limit
the ground state approaches the classical checkerboard Néel product state with spin-flip gap
$\Delta \approx h + \frac{1}{2}(2 + J_\perp)$.

## Exact reflection positivity in the checkerboard-rotated frame

For every even $L$, conjugating $H_L$ by the checkerboard sublattice rotation
$U = \prod_{(1,j): j\text{ odd}} e^{i\pi S^y} \prod_{(2,j): j\text{ even}} e^{i\pi S^y}$
(`HeisenbergLadder.rungRot`) maps every antiferromagnetic bond (both legs and rungs) to
$-(X \otimes X + A \otimes A + Z \otimes Z)$ (with real $X = S^x$, $A = i S^y$, $Z = S^z$) and
maps the checkerboard staggered field $+h \sum_j (-1)^j (S_{1,j}^z - S_{2,j}^z)$ onto the
**uniform** real diagonal on-site field $+h \sum_j (S_{1,j}^z + S_{2,j}^z)$.

Hence, in the rotated frame with trivial internal cell reflection $F = I_4$,

```math
-h_{\mathrm{leg}} = \sum_{a=1}^2 \big(X_a \otimes X_a + A_a \otimes A_a + Z_a \otimes Z_a\big),
\qquad o = -J_\perp (X \otimes X + A \otimes A + Z \otimes Z) + h (Z \otimes I_2 + I_2 \otimes Z),
```

which is exact reflection positive with six real factors and unit weights for all $J_\perp, h
\in \mathbb{R}$.

## Symmetries and scaling

In the checkerboard-rotated frame, $X \otimes X + A \otimes A$ changes $S_1^z + S_2^z$ by
$\pm 2$, leaving exact $\mathbb{Z}_2$ spin-parity conservation (`charge = [0, 1, 1, 0]`,
`modulus = 2`), exact on-site leg exchange (`swap_matrix(2)`), and lattice reflection
(`reflection = I_4`, all momentum blocks real symmetric).

| Ring length $L$ rungs ($N$ spins) | Hilbert space $4^L$ | Max real block dim | Cost |
|---:|---:|---:|---|
| 4 (8 spins) | 256 | $\le 18$ | $< 0.02$ s |
| 8 (16 spins) | 65,536 | $\le 2,070$ | dense $\sim 25$ s; Ritz $\sim 2$ s |

## Candidate routes

### Route 1: Coupled half-length Ritz seeds at $n_0 = 4$ rungs ($L = 4$ complete + $L = 8$ Ritz)
Complete verified $L = 4$ spectrum ($4^4 = 256$) plus sparse Rayleigh–Ritz lower bounds on
$Z_8(\beta_0)$ and $Z_8(2\beta_0)$ across all 20 real symmetry blocks ($4^8 = 65,536$, max block
dim $\le 2,070$, ~2–3 s per point, $< 1.5$ GB RAM). Covers every even $L \ge 4$ rungs ($N \ge 8$
spins).

### Route 2: Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$ dense)
Dense $L = 8$ without integer $U(1)$ charge has blocks up to dim $2,070$ (~25–40 s per point);
we compare Route 1 and Route 2 on the screening scan to verify whether coupled Ritz matches the
dense reach at a small fraction of the runtime.

## Chosen route

Screen Route 1 (coupled $n_0 = 4$ Ritz, and spot-check against Route 2) across
$J_\perp \in \{1/2, 1, 2\}$ and $h \in \{3, 2, 3/2, 1, 3/4, 1/2\}$. Certify a clean 2D grid of
12–15 points and formalize every point in Lean 4 directly for the **physical** staggered-field
Heisenberg ladder (`Leaderboard.Models.HeisenbergLadderStaggeredField`,
`Chains.HeisenbergLadderStaggeredField`, `Records.HeisenbergLadderStaggeredField`).

## Outcome

Route 1 (coupled half-length $n_0 = 4$ rung Ritz seeds: complete verified $L = 4$ spectra plus
sparse Rayleigh–Ritz lower bounds on $Z_8$ across all 20 real symmetry blocks, 24/12 levels)
succeeded cleanly in ~2–3 s per point. Twelve parameter points were certified across
$J_\perp \in \{1/2, 1, 2\}$ (including $h \in \{3, 2, 3/2, 1\}$ right at the isotropic ladder
$J_\perp = 1$, and reaching $h = 3/4$ at $J_\perp = 2$) and formalized directly for the
physical staggered-field ladder spectrum in `Leaderboard.Models.HeisenbergLadderStaggeredField`,
`Chains.HeisenbergLadderStaggeredField`, and `Records.HeisenbergLadderStaggeredField`, covering
every even $L \ge 4$ rungs ($N \ge 8$ spins). Full certification ran in 1 m 17 s and full
`--full` Ritz replay in 57 s (~1.44 GB peak RSS).
