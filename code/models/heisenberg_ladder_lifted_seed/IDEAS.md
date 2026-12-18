# Routes to a certificate for the two-leg Heisenberg ladder at weak rung coupling

The certificates of [`code/models/heisenberg_ladder`](../heisenberg_ladder/README.md) stop at
$J_\perp = 17/8$: seeds from complete spectra need $n_0 \le 4$ rungs, coupled seeds $n_0 = 6$, and both
fail at $J_\perp = 2$ (an open target of the leaderboard). The isotropic ladder $J_\perp = 1$ has the gap
$\Delta \approx 0.5025$ and the correlation length $\xi \approx 3.2$ rungs. A direct seed needs
$n_0 \approx 20\xi$ rungs at $\beta_0 \approx 10/\Delta$, far beyond exact diagonalization.

## Candidate routes

1. **Complete spectra or coupled seeds.** $n_0 = 8$ rungs needs the ring of 16 rungs (32 spins). Not
   feasible, and by the scaling above the seed would fail anyway.
2. **Perturbation from the rung-singlet limit.** The polymer expansion around $J_\perp = \infty$ converges
   for strong rungs only. At $J_\perp = 1$ the leg and rung couplings are equal, so there is no small
   parameter.
3. **Certified thermal matrix-product operators.** The seed at $n_0 \approx 60$ rungs, $\beta_0 \approx 20$
   needs rigorous truncation bounds that are not available at this accuracy.
4. **Temperature lifting from twisted traces** (the route of [`code/models/spin1`](../spin1/README.md) and
   [`code/models/blbq_lifted_seed`](../blbq_lifted_seed/README.md)). The ladder is a reflection-positive
   ring with one rung per cell and the internal reflection $F = \sigma^y \otimes \sigma^y$. A rung carries
   integer spin ($0 \oplus 1$), so the twists $1$, $R_z(\pi)$, $R_z(2\pi/3)$ split the transfer spectrum
   into the three sectors $I, O, N$ exactly as for the spin-1 chain. Short twisted rings at one $\beta_0$
   give caps on the transfer eigenvalues, powers of the caps cover long rings, and one matrix-product
   state gives the ground energy of the ring of $2 n_0$ rungs.
   - The spin-1 chain ($\xi \approx 6$ sites) needed rings of 14 sites, that is $2.3\,\xi$. Rings of 10 and 12
     rungs are $3.1\,\xi$ and $3.8\,\xi$ here, so the caps should be sharper in units of the gap.
   - Cost: the ring of 12 rungs has 24 spins. Its blocks of fixed $S^z$ and momentum have dimension at
     most $2.3 \times 10^5$, the size of the 16-site blocks of the spin-1 chain. Only a few low levels per
     block are needed, because the tail bound from reflection positivity (`METHOD.md` of
     `blbq_lifted_seed`, Lemmas 2 and 3) covers the rest. The ring of 8 rungs ($4^8$ states) is still
     diagonalized completely, but its blocks have dimension 1600, so its enclosed spectrum is stored
     and recomputed only by `check.jl --full`.
   - Scaling: the cost grows like $4^n / n$ per block; the required $n$ grows linearly with $\xi$. Rings
     of 14 rungs (blocks of dimension $1.4 \times 10^6$) would need a matrix-free Lanczos code.

## Choice

Route 4, with the code of `blbq_lifted_seed` generalized from spin-1 sites to cells with $d$ states,
integer charges, and an on-site term. The cheapest experiment that could rule it out is a
floating-point scan of the seed formulas from the rings of at most 10 rungs.

## Outcome

Route 4 works at both couplings.

- $J_\perp = 1$: with rings of at most 10 rungs the scan gives a seed at $(n_0, \beta) = (40, 49/2)$ and a
  bound near 0.236; the rings of 12 rungs raise it to the certified $\Delta_L \ge 0.243783$ for even
  $L \ge 48$, from the seed $(48, 30)$. The gap of the 12-rung ring is 0.5148, so the bound is about half
  of the gap. As for the spin-1 chain, the cap $v_I$ of the leading sector limits the bound: it exceeds 1
  by $1.2 \times 10^{-4}$ because the traces of rings of at most 12 rungs still contain the excited
  states of those rings, and longer rings would be needed to lower it. The same trace table without the
  temperature lift gives a seed at $(24, 16)$ and $\Delta_L \ge 0.206677$ for even $L \ge 24$.
- $J_\perp = 2$: rings of at most 10 rungs give $\Delta_L \ge 0.831341$ for even $L \ge 20$ (the gap of the
  10-rung ring is 1.2820). Rings of 12 rungs were not computed at this coupling.
- The sector decomposition of the twisted traces had to be proved for a cell with an internal
  reflection (`METHOD.md`, Section 1); the Lean library has it only without one.
- Not tried: $J_\perp < 1$, where the correlation length grows and rings of 14 rungs or more would be
  needed.
