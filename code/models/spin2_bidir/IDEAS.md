# Spin-2 Heisenberg chain on even rings

We seek a gap bound above $1/100$ at unit exchange. The project already
has a [conditional Lean theorem](../spin2/README.md) at this value. The
[calculation of Yuan, Li, Jiang and Qi][yuan] uses the ordinary trace,
finite ground energy estimates and spectral ordering on both axes to
obtain $1/6200$. A [subsequent proposed bound][later] is $1/512$.
Here the question is how to obtain a sufficiently accurate trace on both
axes without access to the trial archive of the projected proof.

## Candidate routes

1. **Ordinary trace.** At fixed time, use a small-ring moment bound and
   the suppression of nonzero winding by a distributed imaginary twist.
   In both directions track an upper bound on the leading summand and
   the three equal weights at the next level. Given $m$ lengths and $k$
   inverse temperatures, trying every earlier point on either line costs
   $O(mk(m+k))$ per iteration. A geometric grid controls this cost even
   for very long rings. The main obstacle is cooling using only the
   finite-size gap $2/L$. Many excited states can be assigned to that
   threshold.
2. **Projected trace.** Use the
   [four traces of Paper V](../spin2/METHOD.md#paper-v-projected-trace).
   Both axes admit a scalar contribution and groups of twisted weights.
   This suppresses the low triplets of the ordinary trace. The obstacle
   is the variance of the leading trial and how much of the remaining
   mass can be assigned to a single state. Bounds on additional weights
   in disjoint sectors matter on each axis. A projected estimate would
   still need a separate deduction for the ordinary seed purities.
3. **Boundary from a matrix product state.** Compress the Hamiltonian
   and the edge spin of a half chain to the virtual space of a single
   rotation-invariant trial. In the spatial transfer representation
   this gives a trial history function. Norm, first and second moments
   are heat traces with two auxiliary ends and zero, one or two bulk
   sites. The variational estimate of the transfer eigenvalue applies
   at all lengths. Dense work scales as the cube of the largest block
   dimension, independent of length and, for full diagonalization, of
   inverse temperature. The two-site moment is the largest. The
   compression that optimizes an energy need not give a good estimate
   of a finite-temperature spatial eigenvector.

## Choice

Test the third route for supplying the spatial inputs of the second.
Use the existing symmetric dimension-295 trial as a starting point.
First compare the Rayleigh quotients and variances against the sizes in
the [scalar calculation](../spin2/scripts/paper_v/scalar/tables.jl).
Only if there is enough margin is it worth verifying the block spectra
and performing a full comparison.

## Outcome

This is a plan. The spatial and thermal inputs remain open.

[yuan]: https://github.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture
[later]: https://github.com/lefttosolve2/open-math-agents/pull/416097
