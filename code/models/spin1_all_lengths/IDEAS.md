# Spin-1 Heisenberg ring with resolved excitations

The existing twisted trace calculation through 14 sites has two losses.
A cap on the leading spatial eigenvalue sets a ceiling on the pressure at
moderate inverse temperature. At a fixed length, estimating the largest
excited thermal weight by a third of the entire excited mass then charges
every momentum to the lowest triplet.

## Candidate routes

1. Tighten the spatial cap. Try moment filters that also use odd lengths of the
   self-adjoint one-site transfer operator. Odd lengths can constrain its spectrum
   even in a proof for even lengths alone. Try the next even
   length with a small number of certified low levels and a tail from the shorter
   lengths. The expensive part grows exponentially in the longest *input* ring,
   independently of the seed size. The filters are small polynomial calculations.
2. Bound the contributions of nonzero relative momenta from below, through
   Rayleigh quotients on translated spin insertions in a matrix-product state.
   A known weight away from the first triplet reduces the mass it can carry.
   One needs disjoint subspaces, controlled norms and an upper bound on the
   absolute energies. A fixed tensor makes transfer powers reusable for many
   lengths. A poor dispersion or a loose extensive energy error could erase
   the gain at low temperature.
3. Prove a multiplicity result for spatial excitations. This would require new
   information about the transfer spectrum. Even assuming threefold degeneracy
   in both directions gives only a modest gain in a preliminary floating-point
   test, so concentrate on the first two alternatives.

Use a finite pressure comparison over a mesh of lengths and temperatures.
Power sums in both directions bound the shifted traces once one has upper
bounds on the two leading rates. A maximum argument can verify both lists
simultaneously. With geometric spacing the number of grid points grows as the
product of the logarithms of seed length and inverse temperature. Use the
ordinary two-purity doubling criterion at the resulting seed.

## Odd rings and twists

The even calculation gave $7/20$ in a preliminary certificate. Aim for the same
bound at **every** length. Reflection positivity still supplies a self-adjoint
one-site transfer operator, but the sign of a negative eigenvalue enters the trace
at odd lengths. Also, the odd ring is not bipartite, so the first excited energy
might be a singlet. A factor of three cannot be assumed there.

* At long lengths use the concentration of the spatial power sum at an even
  length. If the leading term is positive and simple, the sum of absolute values
  of all other terms controls any cancellation at a longer odd length. This
  should work even with a spin rotation at the seam. Use the same estimate at
  a slightly larger inverse temperature to get a lower bound on the ground
  weight. In the doubling range, bound the twisted thermal purity directly.
  These tests cost a small number of scalar operations per grid interval.
* At intermediate lengths the leading error could still cost a factor of three.
  Subtract the weights from the same insertion at half-integer offsets from
  momentum $\pi$. Check separately whether a small gap might coincide with a
  trial level. For fixed bond dimension, contracting all separations on a list
  of rings costs at most a quadratic number of transfer operations in the
  largest such length. This list should stop well before the asymptotic seed.
* At short lengths include odd moments. Estimate unlisted thermal weights by
  positive moment matrices on the spatial side. A polynomial upper bound on
  each signed power should resolve the strong cancellation between sectors.
  This adds a few short-ring spectra and scalar inequalities. Simply replacing
  odd powers by absolute values loses most of the available margin here.

## Outcome

The [certificate](README.md) gives $7/20$ on every periodic ring from two
sites onward. The even calculation uses partial spectra through length 16,
a charged insertion of bond dimension 24 and spatial triplet counting from
a rotated Trotter network. Odd moments through 13 and one-sided Hermite
interpolation suffice for the short odd rings. Above 95 sites the even
pressure estimates give both an upper bound on the trace and a lower
bound on the ground weight. From 328 sites onward no momentum trials on
the target ring are needed, and the proof works uniformly in a rotation
of the closing bond. See [Sections 9–12](METHOD.md) for the signed estimates.
