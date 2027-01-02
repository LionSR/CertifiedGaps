# Spin-2 Heisenberg chain on even rings

We seek a gap bound above $1/100$ at unit exchange. The project already
has a [conditional Lean theorem](../spin2/README.md) at this value. The
[calculation of Yuan, Li, Jiang and Ye][yuan] uses the ordinary trace,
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

4. **Bulk energy.** The limiting negative ground energy per site must
   reach 4.76124820. A large periodic trial needs traces of high powers
   of a transfer matrix. Instead join one-site amplitudes with exactly
   matching left and right densities and compare the resulting local
   state to a trial with a small transfer residual. The cost of the
   exact contraction is cubic in the largest multiplicity for a fixed
   list of spins, independent of length and inverse temperature. The
   challenge is to avoid amplification of the residual by the inverse
   of the smallest Schmidt weight. A trace inequality does this.

5. **Long rings.** Use the bulk tensor also for the 160- and 256-site
   thermal variances. Diagonalizing the transfer on multiplicity
   matrices is expensive, but only its outermost modes survive the
   large powers. Try checking both tails by a low-rank shift and
   Cholesky residuals. The cost is cubic in the sector dimensions,
   independent of inverse temperature. Bounding the eigenvectors
   accurately enough to handle cancellation in the variance is the
   main risk.

6. **Twisted rings.** On the two longest rings use one rank-one link
   between matrix product tensors. At fixed site tensor the energy
   and norm are quadratic forms in this link. Diagonalize the small
   transfer blocks and sum the momentum phases to build both forms.
   Only one side of each product needs a slowly decaying mode. The
   proposal then costs at most linearly in the length with cubic
   matrix work in the multiplicity spaces. Try an exact check of the
   resulting vector by repeated squaring and angular recoupling.

7. **Recover ordinary purities.** The projection deletes the spin-one
   multiplets. Count the higher spins directly and rotate the entire
   weight-one subspace in the two directions of the distributed twist.
   The cost in the resulting trace comparison is exponential in the
   ratio of inverse temperature to length. Keep that ratio bounded on
   a geometric grid and track the two orientations of each edge
   separately. The scalar work is logarithmic in length up to the
   ordinary seed, with a proof by comparison needed for the infinite
   tail. Use the same grid to test excitation energies at shorter
   lengths, where a trace upper bound on its own can be too weak.

## Choice

Test the third route for supplying the spatial inputs of the second.
Use the existing symmetric dimension-295 trial as a starting point.
First compare the Rayleigh quotients and variances against the sizes in
the [scalar calculation](../spin2/scripts/paper_v/scalar/tables.jl).
Only if there is enough margin is it worth verifying the block spectra
and performing a full comparison.

## Outcome

Choosing multiplets by the lowest compressed boundary energy worked
poorly. At $\beta=7$ and auxiliary dimension 82 the Rayleigh estimate
was about 0.921 with variance 0.101. Retaining the largest Schmidt
weights at dimension 78 gave 1.018 and 0.00147. Preconditioning BFGS
by the mixed derivative of the zero-site log trace then brought the
variance to about 0.000046 at the same dimension. These are exploratory
floating-point values.

Optimizing each charged insertion for the **margin** in its quotient
inequality avoids directions with small norm. This matters because the
verification cost in absolute error scales with the size of the tensor
entries. See [METHOD.md](METHOD.md) for the calculation and [the study
results](README.md#seeds-and-certified-bounds) for the individual length steps.

The first three length steps use dimensions 78, 115 and 115. At
$\beta=10$ the original use of the variance misses the reference
ceiling by about 0.00011. Keeping the second weight forced by the
variance in the convex maximization closes that step with the **same**
trial and spectral enclosures.

For the other axis, balance the transfer of the tracked tensor and
truncate to virtual dimension 96. Use the derivative of its finite-ring
transfer power to optimize the singlet. For each charged state start
from dimension 24 and vary both the tensor and the charged insertions.
The cost for a singlet evaluation is cubic in the block sizes and
logarithmic in length using binary powering. Charged trials also need
the convolution of ket and bra insertion counts. Their verification
requires only an energy estimate. For the singlet, the variance is
important.

The 24-site trial by itself does not meet the thermal target when
starting with the printed ceiling. The stronger initial moment bound
and the improved comparisons along the preceding path make it work.
At 36 sites the unfiltered variance upper bound 0.01174396 is too
large. A quadratic filter using moments through degree six reduces
it to 0.00045099. This suffices for the next thermal step and
connects the calculation to the spatial estimate at 54 sites.

At $\beta=22$, dimension 104 gave variance about 0.000227. Applying the
transfer operator once improved this to about 0.000016 in a truncated
spectral calculation. The target in Paper V is 0.000006111. Even this
test now needs heat traces with up to four physical sites between the
auxiliary ends. This motivated the sparse complement bound below.

For the bulk input we first tested the residual inequality with a
trial derived from [Samuil Petkov's published tensor][petkov].
Independently optimizing the repository's own dimension-295 tensor
and growing the multiplicities gave a self-contained proposal. At
dimension 510 the exploratory negative energy was about 4.76124816,
below the required 4.76124820. Dimension 686 clears this threshold
and matches the multiplicities of the sibling transfer routines.
All stored trials here start from the repository data.

Using only the leading eigenvalue in each of the first two sectors
gives inaccurate long-ring variances. We use both transpose parities
and all 13 spins, bounding the discarded spectrum on both sides.
At 80 sites a cutoff around 0.70 left too much error in the second
moment. Choosing cutoffs between 0.63 and 0.66 also resolves this
length. This gives singlet trial estimates independently of the
connected trace calculation.

For the negative spatial mode at $\beta=32$, reusing the 24-multiplet
boundary optimized for the uncharged trial at $\beta=22$ worked better
than using the 27-multiplet one from $\beta=10$. The smaller boundary
gave a verified magnitude above 0.97024. This falls short of the
reference magnitude 0.97033 in isolation. We therefore keep the
measured values through all three final comparisons.

For twisted trials the Hamiltonian and norm both depend quadratically
on a single virtual spin-one link. Building their full matrices from
the leading modes is inexpensive. In the search, reducing the virtual
dimension from 137 to 96 raised the estimated shifted energy at
length 256 and the first odd harmonic near momentum $\pi$ from 0.10725
to 0.14271. The latter is too high for the final comparison. Use the
larger site and check the rounded links without spectral truncation.
The ordinary quintets are less sensitive. A separate dimension-24
ansatz gave estimated shifted energies of 0.3660 and 0.3391 at 54
and 80 sites. These search values are floating-point diagnostics.

For a power iteration, each auxiliary problem has up to four spin-two
sites, or $625D^2$ basis states before symmetry reduction. Use the
Schur split from [the sibling code](../spin2/scripts/paper_v/transfer/schur.jl)
to make the size manageable. The split diagonalizes each half before
inserting the central bond. Checking positivity on the complement
reduces to a small matrix of overlaps with approximate solutions of
sparse linear systems. At fixed cutoff this costs one sparse matrix
product per iteration with as many columns as free pairs above the
split threshold. It avoids storing a dense matrix on the full sector.

At $\beta=22$ the exploratory dimension-144 singlet gave variance near
$3.38\cdot10^{-6}$ after the iteration. For the charged insertions
the same boundary exceeded the angular code's cap of 1024 terms per
row. The comparison only uses the norms and Rayleigh quotients of
those trials, so a separate dimension-104 boundary suffices there.
The four-site auxiliary tests keep the same cutoff convention and
compare with diagonalization by physical magnetization.

The enclosed variances after one power iteration are at most 0.00000378
and 0.00000345 at inverse temperatures 15 and 22. The two orientations
of the projected comparison can start from different bounds at length
256. A useful pair of inverse temperatures for the ordinary seed is
60 and 100. The first is chosen to keep the trace close to one, and
the second to control its logarithm divided by the inverse temperature.
For the shorter rings try the four-site transverse norm suggested in
[the scalar continuation](../spin2/scripts/paper_v/scalar/continuation.jl).
It lowers the cost of the twist in the charged excitation test.

The connected calculation gives $F_\kappa(256,32)\le1.330789$ and
$F_\kappa(256,72)\le1.062742$. Using the two additional inverse
temperatures above yields an ordinary seed at 139968 sites and
inverse temperature 18225. The 48-step interval bound at that
seed exceeds 0.01513. The finite comparisons extend the strict
bound $3/200$ to all even lengths from 320 sites. See
[the ordinary seed argument](METHOD.md#from-projected-traces-to-an-ordinary-seed).

[petkov]: https://github.com/lefttosolve2/open-math-agents/pull/329863

[yuan]: https://github.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture
[later]: https://github.com/lefttosolve2/open-math-agents/pull/416097
