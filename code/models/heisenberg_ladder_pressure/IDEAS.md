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

