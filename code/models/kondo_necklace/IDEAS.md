# Kondo necklace: route analysis

## Why this model

The Kondo necklace is the spin-only model of a one-dimensional Kondo insulator. Whether its spin gap
opens at any $J > 0$ was disputed: exact diagonalization up to 12 sites was read as a finite critical
coupling ([Santini and Sólyom, 1992](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.46.7422)),
bosonization and DMRG as $J_c = 0$
([Otsuka and Nishino, 1995](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.52.15066)), and a
flow-equation study of the $\mathrm{SU}(2)$ version also points to $J = 0$ as the only critical point
([Essler, Kuzmenko and Zaliznyak, 2007](https://arxiv.org/abs/0704.2343)). We found no rigorous lower
bound on its gap in the literature.

## Reflection positivity

Only the chain spin crosses the mirror, and its bond is that of the XXZ chain with $D \ge 0$. The
Kondo term is on-site, so it only has to be real and even under the cell reflection. The model is
the two-leg ladder of `code/models/xxz_ladder` with one leg coupling removed.

## Routes

1. **Complete spectra of 4 and 8 cells.** Blocks of dimension at most a few thousand; cheap. In a
   floating-point scan the seeds converge at $J = 5/4$ ($D = 0$, the weakest coupling scanned) and at
   $J = 3/2$ but not $J = 5/4$ ($D = 1$).
2. **Coupled seed at $n_0 = 6$** from Ritz bounds of 12 cells (24 spins). Not tried: route 3 reaches a
   longer ring at lower cost.
3. **Coupled seed at $n_0 = 8$** from the complete 8-cell spectrum and a variational energy of the
   16-cell ring (32 spins, out of reach of diagonalization). With
   $x = 2 \log Z_8(\beta_0) + \beta_0 E$, the defects are at most $1 - e^{-x}$ and $1 - e^{-2x}$. The cost is
   one matrix-product contraction.

## Outcome

Route 1 for $J \ge 3/2$ ($D = 0$) and $J \ge 2$ ($D = 1$), route 3 below. Route 3 reaches $J = 4/5$ and
$J = 1$. It is then limited by the 8-cell ring: thermal excitations and the finite-size energy
$E - 2E_0(8)$ both enter $x$. Weaker coupling needs complete spectra of 10 or 12 cells, or twisted
traces with temperature lifting as in `code/models/blbq_lifted_seed`.
