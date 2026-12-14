# Frustrated two-leg spin-1/2 XXZ ladder (`frustrated_xxz_ladder`): route analysis

## Model

Periodic two-leg spin-1/2 XXZ ladder with cross-plaquette diagonal exchange $J_\times \in [-1, 1]$,
XXZ anisotropy $\Delta \ge 0$, and rung coupling $J_\perp > 0$ on a ring of $L$ two-spin rungs
($N = 2L$ spins, local cell dimension $d = 4$):

```math
H_L = \sum_{j=1}^L \Bigl[
  h^{\mathrm{XXZ}}_{(1,j),(1,j+1)}(\Delta) + h^{\mathrm{XXZ}}_{(2,j),(2,j+1)}(\Delta)
  + J_\times\bigl(h^{\mathrm{XXZ}}_{(1,j),(2,j+1)}(\Delta)
                  + h^{\mathrm{XXZ}}_{(2,j),(1,j+1)}(\Delta)\bigr)
  + J_\perp\, h^{\mathrm{XXZ}}_{(1,j),(2,j)}(\Delta)
\Bigr],
```

where $`h^{\mathrm{XXZ}}_{a,b}(\Delta) = S_a^x S_b^x + S_a^y S_b^y + \Delta\, S_a^z S_b^z`$ with
$`\mathbf{S} = \frac{1}{2}\boldsymbol{\sigma}`$. At $J_\times = 0$ this reduces to the unfrustrated
XXZ ladder, and at $\Delta = 1$ to the isotropic frustrated Heisenberg ladder. We explore the
strongly frustrated non-integrable coupling $J_\times = 1/2$ and the composite-spin line
$J_\times = 1$ (where rung singlets remain exact local eigenstates even for $\Delta \ne 1$, giving
a first-order transition to the spin-1 XXZ chain) across XY ($\Delta = 0$), easy-plane
($\Delta = 1/2$), and Ising-like ($\Delta = 2, 3$) regimes.

## Reflection positivity

In the physical $S^z$ basis (zero frame change, zero constant shift), let $G_y = i S^y$,
$U = 2 G_y = e^{i\pi S^y}$, and $F = U \otimes U$. Since $U^\top = -U$ and $U^2 = -I_2$, the cell
reflection $F$ is a real symmetric involution ($F^\top = F$, $F^2 = I_4$) satisfying
$F S_a^x F = -S_a^x$, $F G_{y,a} F = +G_{y,a}$, and $F S_a^z F = -S_a^z$ on each leg
$a \in \{1, 2\}$. Thus $F o F = o$ for the real symmetric rung term
$`o = J_\perp(S_1^x S_2^x - G_{y,1} G_{y,2} + \Delta S_1^z S_2^z)`$, and for every $\Delta \ge 0$
and $|J_\times| \le 1$ the inter-rung bond satisfies the exact rational reflected RP identity

```math
-h_{\mathrm{bond}}
  = \frac{1 + J_\times}{2}\Bigl(
      C_{x,+} \otimes F C_{x,+} F + C_{y,+} \otimes F C_{y,+} F
      + \Delta\, C_{z,+} \otimes F C_{z,+} F
    \Bigr)
  + \frac{1 - J_\times}{2}\Bigl(
      C_{x,-} \otimes F C_{x,-} F + C_{y,-} \otimes F C_{y,-} F
      + \Delta\, C_{z,-} \otimes F C_{z,-} F
    \Bigr),
```

with real symmetric $C_{x,\pm} = S_1^x \pm S_2^x$, $C_{z,\pm} = S_1^z \pm S_2^z$, and real
antisymmetric $C_{y,\pm} = G_{y,1} \pm G_{y,2}$ (collapsing to 3 factors at $J_\times = \pm 1$ and
dropping the $z$ factors at $\Delta = 0$). This directly defines the physical-basis Lean 4 `RPRing`
in `Leaderboard.Models.FrustratedXXZLadder` with no frame change and zero edits to `code/lean/`.

## Candidate routes

1. **Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$; $N = 8, 16$ spins) in the physical
   $S^z$ basis (chosen).**
   - *Symmetry reduction:* Total rung magnetization `charge = [2, 0, 0, -2]` (conserved $U(1)$),
     global spin flip `charge_flip = X ⊗ X`, leg exchange `SWAP`, rung translations, and trivial
     lattice reflection `I_4` split the 8-rung ($4^8 = 65{,}536$-dimensional) Hamiltonian into 91
     real symmetric blocks of maximum dimension only 715.
   - *Scaling:* Complete dense `verified_eigen` at $L = 4$ and $L = 8$ takes ~8–12 s per point and
     $< 1.3$ GB RAM, yields uncoupled seed enclosures $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$
     with eigenvalue radii $\sim 10^{-8}$, and feeds physical-basis 14-step Lean 4 `Record.Seeded`
     theorems for every even $L \ge 4$ rungs ($N \ge 8$ spins, $4 \mid N$).
   - *Reach:* Frustration shrinks correlation lengths inside the rung-singlet phase, allowing
     $n_0 = 4$ to reach remarkably close to the rung-singlet phase boundary across all four
     anisotropies $\Delta \in \{0, 1/2, 2, 3\}$.
2. **Coupled $n_0 = 6$ rung Ritz seeds ($L = 6, 12$; 24 spins).**
   - *Why not primary:* Much heavier (~10 min per point) and unnecessary for a broad first phase
     diagram across both $J_\times = 1/2$ and $J_\times = 1$ with full Lean 4 formalization.
3. **Strong-rung perturbation around $J_\perp \to \infty$.**
   - *Why not primary:* Operator-norm bounds degrade well above the frustration-stabilized phase
     boundary and miss the sharp composite-spin transition at $J_\times = 1$.

## Outcome

Route 1 succeeded across both $J_\times = 1/2$ and $J_\times = 1$ for all four anisotropies
$`\Delta \in \{0, 1/2, 2, 3\}`$. All 25 points were certified via `certify.jl` (4 m 04 s, max
eigenvalue radius $4.56 \times 10^{-9}$), replayed in full via `check.jl --full` (3 m 31 s), passed
all 42 unit tests (`test/runtests.jl`, 28 s), and were formalized directly in the physical $S^z$
basis in Lean 4 (`Leaderboard.Models.FrustratedXXZLadder` and
`Leaderboard.Records.FrustratedXXZLadder`), proving uniform gaps for every even $L \ge 4$ rungs. On
the composite-spin line $J_\times = 1$, $n_0 = 4$ certifies all four anisotropies down to
$J_\perp = 7/4$ ($\Delta_L \ge 0.300676, 0.659814, 1.033724, 0.913502$), directly above the
first-order rung-singlet transition (crossed by $J_\perp = 3/2$ for all four $\Delta$). At
$J_\times = 1/2$, $n_0 = 4$ reaches the admissibility boundary on every anisotropy ($J_\perp = 9/4$
at $\Delta = 0, 2$; $J_\perp = 2$ at $\Delta = 1/2$; $J_\perp = 3$ at $\Delta = 3$).
