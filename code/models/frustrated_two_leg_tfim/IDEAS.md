# Frustrated two-leg transverse-field Ising ladder (`frustrated_two_leg_tfim`): route analysis

## Model

Periodic two-leg transverse-field Ising ladder with diagonal (cross-plaquette) Ising couplings
$J_\times \in [-1, 1]$ on a ring of $L$ two-spin rungs ($N = 2L$ spins, local cell dimension
$d = 4$):

```math
H_L = -\sum_{j=1}^L \Bigl[
  Z_{1,j} Z_{1,j+1} + Z_{2,j} Z_{2,j+1}
  + J_\times\,(Z_{1,j} Z_{2,j+1} + Z_{2,j} Z_{1,j+1})
  + Z_{1,j} Z_{2,j}
\Bigr] - g \sum_{j=1}^L (X_{1,j} + X_{2,j}).
```

At $J_\times = 0$ this reduces to `two_leg_tfim`. For $J_\times < 0$, the antiferromagnetic
diagonal couplings frustrate the ferromagnetic leg and rung bonds, suppressing the critical
transverse field $g_c(J_\times)$ near $J_\times = -1/2$ and driving a transition from a
ferromagnetic to a staggered-rung ordered phase as $J_\times \to -1$ (where the bond becomes
purely rank-1 in $Z_1 - Z_2$). For $J_\times > 0$, ferromagnetic diagonals reinforce the ladder
ordering and increase $g_c(J_\times)$. We study four slices spanning the full reflection-positive
window $[-1, 1]$: $J_\times \in \{-1, -1/2, -1/4, 1/2\}$.

## Reflection positivity

In the unrotated physical $Z$-basis (zero shift, trivial internal reflection $F = I_4$), the
nearest-neighbor rung-to-rung interaction satisfies the exact rank-2 rational identity

```math
-h_{\mathrm{phys}} = Z_1 \otimes Z_1 + Z_2 \otimes Z_2
                     + J_\times\,(Z_1 \otimes Z_2 + Z_2 \otimes Z_1)
                   = \frac{1 + J_\times}{2}\,(Z_1 + Z_2) \otimes (Z_1 + Z_2)
                     + \frac{1 - J_\times}{2}\,(Z_1 - Z_2) \otimes (Z_1 - Z_2),
```

with nonnegative rational weights $(1 \pm J_\times)/2 \ge 0$ for every $J_\times \in [-1, 1]$,
real diagonal (symmetric) factors $C_\pm = Z_1 \pm Z_2$, and real symmetric on-site term
$o_{\mathrm{phys}} = -Z_1 Z_2 - g(X_1 + X_2)$. This directly defines the physical-basis Lean 4
`RPRing` in `Leaderboard.Models.FrustratedTwoLegIsing` with zero frame change and zero edits to
`code/lean/`.

For symmetry-reduced computation, conjugating every rung by the exact rational orthogonal
Hadamard matrix $`W = \frac{1}{2}(H \otimes H)`$
($`H = \bigl(\begin{smallmatrix} 1 & 1 \\ 1 & -1 \end{smallmatrix}\bigr)`$,
$W^\top = W$, $W^2 = I_4$) swaps $X \leftrightarrow Z$ and preserves the exact rank-2 RP form
(with factors $X_1 \pm X_2$) while diagonalizing the global $\mathbb{Z}_2$ spin-flip parity into
`charge = [0, 1, 1, 0]` (`modulus = 2`) alongside leg exchange `SWAP` and trivial lattice
reflection `I_4`.

## Candidate routes

1. **Complete verified spectra at $n_0 = 4$ rungs ($L = 4, 8$; $N = 8, 16$ spins) in the exact
   Hadamard frame (chosen).**
   - *Symmetry reduction:* With $\mathbb{Z}_2$ parity charge (`[0, 1, 1, 0]` mod 2), leg exchange
     `SWAP`, rung translations, and trivial lattice reflection `I_4`, the 8-rung
     ($4^8 = 65{,}536$-dimensional) Hamiltonian splits into 20 real symmetric blocks of maximum
     dimension $\le 2{,}116$.
   - *Scaling:* Complete dense `verified_eigen` at $L = 4$ and $L = 8$ takes ~40–150 s per point
     and $< 1.5$ GB RAM, yields uncoupled seed enclosures
     $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ with no Ritz truncation penalty, and directly
     feeds 14-step physical-basis Lean 4 `Record.Seeded` theorems covering every even $L \ge 4$
     rungs ($N \ge 8$ spins, $4 \mid N$).
   - *Reach:* Especially in the frustrated regime ($J_\times = -1/2, -1/4$), frustration reduces
     the critical field sharply, allowing $n_0 = 4$ to certify uniform gaps down to $g \approx 2$
     and below.
2. **Coupled $n_0 = 6$ rung Ritz seeds ($L = 6$ complete, $L = 12$ sparse Ritz; 24 spins).**
   - *Why not primary:* At $L = 12$ rungs ($4^{12} = 1.68 \times 10^7$), blocks reach dimension
     $\sim 3.5 \times 10^5$, much heavier than $n_0 = 4$ and unnecessary to establish a sharp
     first certified phase diagram across all four $J_\times$ slices with Lean 4 proofs.
3. **Strong-field perturbation around $g \to \infty$.**
   - *Why not primary:* Operator-norm bounds degrade well above $g_c(J_\times)$ and miss the
     frustration-induced suppression of $g_c(J_\times)$ near $J_\times = -1/2$.

## Outcome

Route 1 succeeded across all five reflection-positive slices
$`J_\times \in \{-1, -1/2, -1/4, 1/2, 1\}`$ (extending the initial four slices to include the
reinforcing rank-1 endpoint $J_\times = +1$). All 18 points were certified via `certify.jl`
(34 m 06 s, max eigenvalue radius $1.11 \times 10^{-7}$), replayed in full via `check.jl --full` (31 m 44 s), passed all 47 unit tests (`test/runtests.jl`,
24 s), and were formalized directly in the unrotated physical $Z$-basis in Lean 4
(`Leaderboard.Models.FrustratedTwoLegIsing` and `Leaderboard.Records.FrustratedTwoLegIsing`),
giving certified uniform gaps ranging from $0.128468$ at $(J_\times, g) = (-1/4, 9/4)$ up to
$2.742075$ at $(J_\times, g) = (-1, 5)$ for every even $L \ge 4$ rungs. The non-monotonic
frustration peak in the gap near $J_\times = -1/2$ (e.g., at $g = 4$: $\Delta_L \ge 1.445$ at
$J_\times = -1$, $2.478$ at $J_\times = -1/2$, $2.594$ at $J_\times = -1/4$, and $0.568$ at
$J_\times = 1/2$) is captured rigorously at $n_0 = 4$.
