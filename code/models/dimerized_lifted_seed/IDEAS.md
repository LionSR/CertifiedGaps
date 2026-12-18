# Route analysis: the dimerized spin-1/2 chain at small dimerization

The certificates of [`code/models/dimerized_heisenberg`](../dimerized_heisenberg/README.md) stop at
$\delta = 1/5$ (certified gap $0.0358$), and that model proves that no seed of 2 or 4 cells exists at
$\delta = 1/5, 3/20, 1/10$ and that the coupled seed of 6 cells fails at $\delta = 3/20$. As $\delta \to 0$
the chain approaches the critical Heisenberg chain: the gap closes as $\delta^{2/3}$ (up to logarithms) and
the correlation length grows, so seeds need longer rings than complete diagonalization reaches
($4^{L}$ states for $L$ cells; $L = 8$ is the practical limit of a complete verified spectrum with twists).
The question of this memo is how far below $\delta = 1/5$ a certificate can go.

## Candidate routes

1. **Complete spectra at larger $n_0$.** A seed needs complete spectra of $n_0$ and $2 n_0$ cells. With
   $n_0 = 6$ this is 24 spins, which is out of reach; the existing model replaces the 24-spin spectrum by
   Rayleigh–Ritz bounds (coupled seed) and still fails at $\delta = 3/20$. *Dead below $1/5$.*

2. **Temperature lifting of twisted traces** (`code/models/blbq_lifted_seed`,
   `code/models/heisenberg_ladder_lifted_seed`). Traces of the rings of $4, \dots, 2m$ cells with the three
   twists $1, R_z(\pi), R_z(2\pi/3)$ at one temperature bound the transfer eigenvalues in three symmetry
   sectors; powers of these caps bound the traces of a ring that is several times longer, and one
   matrix-product trial state bounds the ground-state energy of the ring of $2 n_0$ cells from above. The
   seed length is then a free parameter and the ring lengths that have to be diagonalized stay short.
   The dimerized chain has the structure of the ladder: a cell of two spins 1/2 (the states $0 \oplus 1$ of
   $\mathrm{SO}(3)$), a bond that is reflection positive with an internal reflection of the cell (the swap $F$ of the
   two spins, in the frame of `dimerized_heisenberg`), and full spin rotation symmetry. The sector
   decomposition proved for the ladder needs only these properties (to be rechecked line by line in
   `METHOD.md`). Cost: the complete spectra of 4, 6, 8 cells with twists (minutes), a few low levels per
   symmetry block on 10 cells (20 spins, about ten minutes) and on 12 cells (24 spins, 97 blocks of dimension
   up to $2.3 \times 10^5$, about 70 minutes on two cores), and the trial energy in exact arithmetic.
   The quality is set by the ratio of the longest ring to the correlation length: the ladder at
   $J_\perp = 1$ (correlation length 3.2 rungs, rings up to 12 rungs) gave 47% of the gap.
   *Chosen.*

3. **Perturbation theory from the dimer limit $\delta = 1$.** A convergent cluster expansion around decoupled
   dimers gives $\log Z$ with a rigorous remainder only for a small ratio $(1 - \delta)/(1 + \delta)$; the known
   convergence radii of such expansions are far from $\delta = 1/10$, where the ratio is $9/11$. *Not useful
   here.*

4. **Bosonization or the Bethe ansatz at $\delta = 0$.** The point $\delta = 0$ is integrable, but the
   dimerization is a relevant perturbation and no rigorous control of the perturbed partition function is
   known. *No route.*

## Expected reach

The spin velocity at $\delta = 0$ is $\pi/2$ per site, so the correlation length is about $(\pi/2)/\Delta$
sites, that is $\pi/(4\Delta)$ cells. With rings of at most 10 cells and a ratio of at least 3.5
correlation lengths, the method should work for gaps $\Delta \gtrsim 0.28$, which the floating-point levels
below place between $\delta = 1/20$ and $\delta = 1/10$. With 12 cells the same estimate gives
$\Delta \gtrsim 0.23$.

## Cheapest experiment

At $\delta = 1/10$: a trial state from `scripts/trial_state.jl`, the levels of 8 and 10 cells, and
`scripts/scan_seed.jl`. If no admissible seed appears with rings of at most 10 cells, the route fails
at this $\delta$ for tonight's resources, and the result is reported as negative.

## Outcome

OUTCOME_PLACEHOLDER
