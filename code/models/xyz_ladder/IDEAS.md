# Two-leg spin-1/2 XYZ ladder (`xyz_ladder`): route analysis

## Model

Two-leg antiferromagnetic spin-1/2 XYZ ladder on a periodic ring of $L$ two-spin rungs ($N = 2L$
spins), with distinct leg couplings $(J_x, J_y, J_z)$ and isotropic antiferromagnetic rung
exchange $J_\perp$:

```math
H_L = \sum_{j=1}^L \left[ \sum_{\ell=1}^2 \bigl(
  J_x S_{\ell,j}^x S_{\ell,j+1}^x
  + J_y S_{\ell,j}^y S_{\ell,j+1}^y
  + J_z S_{\ell,j}^z S_{\ell,j+1}^z
\bigr) + J_\perp\,\mathbf{S}_{1,j} \cdot \mathbf{S}_{2,j} \right].
```

We study the genuinely non-$U(1)$ XYZ family $(J_x, J_y) = (1, 1/2)$ across three distinct
anisotropy regimes $J_z \in \{0, 1/4, 3/2\}$ (planar asymmetric XY legs, easy-plane XYZ with
$J_x > J_y > J_z > 0$, and easy-axis XYZ with $J_z > J_x > J_y > 0$) and strong-to-moderate rung
couplings $J_\perp$.

## Reflection positivity

In the unrotated physical $S^z$ basis on each two-spin rung ($d = 4$), let
$R = 2i S^y = \bigl(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\bigr)$ and define the
real symmetric rung involution $F = R \otimes R$ ($F^\top = F$, $F^2 = I_4$). Because $R^2 = -I_2$,
conjugation by $F$ acts on single-leg generators as
$F(S_\ell^x)F = -S_\ell^x$, $F(iS_\ell^y)F = +(iS_\ell^y)$, and $F(S_\ell^z)F = -S_\ell^z$, while
preserving the rung exchange
$F(\mathbf{S}_1 \cdot \mathbf{S}_2)F = \mathbf{S}_1 \cdot \mathbf{S}_2$.
Therefore the nearest-neighbor rung-to-rung interaction satisfies the exact reflected
reflection-positivity identity

```math
-h = \sum_{\ell=1}^2 \left[
  J_x\, S_\ell^x \otimes (F S_\ell^x F)
  + J_y\, (i S_\ell^y) \otimes (F (i S_\ell^y) F)
  + J_z\, S_\ell^z \otimes (F S_\ell^z F)
\right]
```

for all $J_x, J_y, J_z \ge 0$ and all $J_\perp \in \mathbb{R}$, with real symmetric on-site term
$o = J_\perp \mathbf{S}_1 \cdot \mathbf{S}_2$ and zero frame change.

## Candidate routes

1. **Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$; 8 and 16 spins) with full discrete
   symmetries (chosen).**
   - *Symmetry reduction:* Even though $J_x \neq J_y$ breaks continuous $U(1)$ spin conservation,
     the ladder retains exact $\mathbb{Z}_2$ spin-parity charge ($n_\uparrow \bmod 2$), total spin
     flip $X \otimes X$, leg exchange $\mathrm{SWAP}$, translation, and trivial lattice reflection
     $I_4$. Every momentum block is real symmetric, reducing the $4^8 = 65{,}536$-dimensional
     8-rung space to 40 real blocks of maximum dimension $\le 1{,}056$.
   - *Scaling:* Complete dense `verified_eigen` at $L = 4$ and $L = 8$ takes ~10–15 s per point
     and < 1.5 GB RAM, yields uncoupled seed enclosures
     $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$
     without any Ritz truncation penalty, and supports direct physical-basis Lean 4 formalization
     for every even $L \ge 4$ rungs.
   - *Reach:* At strong-to-moderate $J_\perp \in [7/4, 3]$, the rung singlet gap is large and the
     correlation length is short ($\xi \lesssim 1$ rung), so $n_0 = 4$ is well inside the
     admissible region.
2. **Coupled $n_0 = 6$ Ritz seeds ($L = 6$ complete, $L = 12$ sparse Ritz).**
   - *Scaling:* At $L = 12$ rungs ($N = 24$ spins), $4^{12} = 1.68 \times 10^7$; dividing by
     $\mathbb{Z}_2 \times \mathbb{Z}_2 \times \mathbb{Z}_2$ and 12 translations leaves blocks of
     dimension $\sim 1.75 \times 10^5$, feasible for selective Ritz on a few blocks if pushing
     closer to $J_\perp \approx 1$, but much heavier than $n_0 = 4$ and unnecessary to establish
     the first certified family across all three XYZ regimes.
3. **Strong-rung perturbation theory around $J_x = J_y = J_z = 0$.**
   - *Why not primary:* Operator-norm perturbation bounds degrade rapidly once
     $\max(J_x, J_y, J_z)/J_\perp \gtrsim 1/4$, whereas $n_0 = 4$ exact spectra certify down to
     $J_\perp = 7/4$ (and $J_z = 3/2$ at $J_\perp = 2$) with sharp bounds.

## Outcome

Route 1 succeeded cleanly across all three anisotropy regimes at $(J_x, J_y) = (1, 1/2)$,
yielding 15 complete verified $n_0 = 4$ certificates ($L = 4, 8$ rungs; 8 and 16 spins; 40 real
symmetry blocks at $L = 8$, largest block dimension 1,078, maximum eigenvalue enclosure radius
$7.35 \times 10^{-9}$), covering **every even $L \ge 4$ rungs** ($N \ge 8$ spins, $4 \mid N$):

- Planar asymmetric XY legs ($J_z = 0$): 6 points down to the $n_0 = 4$ admissibility boundary
  $J_\perp = 15/8$ ($\Delta_L \ge 1.491297$ at $J_\perp = 4$ down to $0.078561$ at $J_\perp = 15/8$;
  $J_\perp = 7/4$ is inadmissible at $n_0 = 4$).
- Easy-plane XYZ legs ($J_z = 1/4$): 6 points down to $J_\perp = 15/8$ ($\Delta_L \ge 1.478836$ at
  $J_\perp = 4$ down to $0.053736$ at $J_\perp = 15/8$; $J_\perp = 7/4$ is inadmissible at
  $n_0 = 4$).
- Easy-axis XYZ legs ($J_z = 3/2$): 3 points down to $J_\perp = 3$ ($\Delta_L \ge 0.859680$ at
  $J_\perp = 4$ down to $0.175857$ at $J_\perp = 3$; $J_\perp = 11/4$ is inadmissible at $n_0 = 4$).

Every certified point also has a companion physical-basis Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.XYZLadder` backed by `Leaderboard.Models.XYZLadder` (proving `oc_eq` and
`bondMatrix_eq` directly in the physical $S^z$ basis with zero edits to `code/lean/`).
