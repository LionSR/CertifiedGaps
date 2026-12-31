# Routes to a sharper gap bound for the two-leg Heisenberg ladder at weak rung coupling

The certificates of [`heisenberg_ladder_lifted_seed`](../heisenberg_ladder_lifted_seed/README.md)
give $\Delta_L \ge 0.243783$ for even $L \ge 48$ at the isotropic point $J_\perp = 1$ (the gap of the
12-rung ring is $0.51478$) and $\Delta_L \ge 0.831341$ for even $L \ge 20$ at $J_\perp = 2$ (the gap of
the 10-rung ring is $1.28197$). They leave the shorter rings open and reach about half of the gap.
The target is a bound closer to the gap on every even ring, from the same finite data.

## Candidate routes

1. **Longer rings in the trace table.** Rings of 14 rungs (28 spins) have symmetry blocks of
   dimension $1.4 \times 10^6$ and need a matrix-free Lanczos code with verified residuals. The cap of
   the leading sector would improve, but the lifted seed charges every excited weight of a ring of
   $n_0/2$ rungs to one level, so the gain is limited. Cost grows like $4^n$. Not chosen.
2. **Finite pressure comparison** (the method of
   [`spin1_all_lengths`](../spin1_all_lengths/METHOD.md), Sections 1–5, which raised the spin-1
   chain from $0.150$ to $0.256$ without momentum trials and to $0.35$ with them). It replaces the
   single lifted seed by a grid of ring lengths and inverse temperatures and two lists of rates,
   the finite-size energy defect $D(n)$ and the excited pressure $P(t)$, which are bounded
   simultaneously by a maximum argument. Its inputs are (a) upper bounds on the shifted traces at
   one inverse temperature $t_0$ for all grid lengths, which the stored trace table gives through
   the sector caps, (b) one variational energy on the longest ring, (c) power sums in both
   directions, and (d) the multiplicity three of the first excited thermal weight. For the ladder
   (c) is reflection positivity with the cell reflection $F$, already used by the lifted seed, and
   (d) is Theorem 1 of the general-spin note for a connected bipartite graph with positive
   couplings, which the even ladder ring is. The spatial multiplicity three of the spin-1
   certificate rests on an argument for the spin-1 chain (its Section 8) and is not available
   here; the comparison is run with spatial multiplicity one. Cost: no new spectra; one long
   power of the trial transfer matrix ($4096 \times 4096$ at $J_\perp = 1$), minutes.
3. **Momentum trials** (Sections 6–7 of the same method): lower bounds on the weights of
   one-magnon states at other momenta, subtracted from the excited mass. For the spin-1 chain this
   step gave $0.256 \to 0.35$. It needs an excitation tensor for the ladder and finite-ring
   contractions with two tensors. A second step after route 2.

The cheapest experiment that could rule out route 2 is a floating-point run of the comparison
on the stored trace table.

## Choice

Route 2 with the stored levels and trial tensors of `heisenberg_ladder_lifted_seed`.

## Outcome

Route 2 works at both couplings, and route 3 at $J_\perp = 1$.

- **Comparison without momentum trials.** The floating-point run on the stored trace table gave a
  decay rate of the trace excess near $0.356$ at $J_\perp = 1$ (base inverse temperature
  $t_0 = 29/2$; $0.350$ at $t_0 = 13$, $0.346$ at $16$, $0.315$ at $18$) and near $1.018$ at $J_\perp = 2$
  ($t_0 = 9$). Both were certified: $0.355$ and $1.015$ on every even ring of at least four rungs.
  With multiplicity three in space the rate at $J_\perp = 1$ would be about $0.354$ at $t_0 = 16$
  instead of $0.346$, so the missing spatial triplet statement costs little.
- **Momentum trials at $J_\perp = 1$.** A background tensor of bond dimension 24 (the leading
  Schmidt multiplets of the stored tensor of bond dimension 64, energy per rung $-1.1560836$) and
  one insertion optimized at the momentum $\pi + 0.2$ give Rayleigh quotients from $0.504$ (390
  rungs, $l = 1$) upward. With them the best base inverse temperature moves down to $t_0 = 12$ and
  the rate rises to about $0.4215$ ($0.4177$ at $t_0 = 13$, $0.4123$ at $11$, $0.395$ at $29/2$).
  Certified: $\Delta_L \ge 0.42$ for every even $L \ge 4$. The range of trial lengths and the number of
  momenta matter little beyond 60 to 224 rungs and $\lceil n/20 \rceil$ ($0.4165$ against $0.4215$).
  Bond dimension 32 lowers the background energy by $1.9 \times 10^{-6}$ per rung and leaves the
  excitation energy at $\pi + 0.2$ unchanged ($0.59355$); it was not used.
- **What limits the bound.** The trace bounds at $t_0$ come from rings of at most 12 rungs, and
  they degrade for $t_0 > 15$ (the cap of the leading sector and the tails of the partial
  spectra), while the loss of the comparison scales like $1/t_0$. Every doubling of the ring
  length in the cascade costs about $\log 2 / t$ in the rate at the current inverse temperature
  $t$, because the excited mass of a ring grows with its length and is charged to three levels.
  Rings of 14 rungs or more levels on the rings of 10 and 12 rungs would allow a larger $t_0$.
- **Not done.** Momentum trials at $J_\perp = 2$ (the bound there is $79\%$ of the gap of the
  10-rung ring already); a Lean formalization; odd rings (the triplet statement needs a bipartite
  ring, and the spin-1 method for odd lengths was not ported).
