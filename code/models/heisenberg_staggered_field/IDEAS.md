# Candidate routes: spin-1/2 Heisenberg chain in a staggered field

Although the staggered longitudinal field $-h \sum_j (-1)^j S_j^z$ has a two-site spatial period in
the physical basis, rotating every odd spin by $\pi$ about the $y$-axis ($U = 2i S^y$) makes the
Hamiltonian translation-invariant with a single-spin unit cell on any even ring $L$. Consequently,
the seed length $n_0$ must be an even integer and counts individual spins. In the physical basis,
total magnetization $S^z$ and translation by two sites commute with $H_L$, decomposing the
$2^L$-dimensional Hilbert space into $(S^z, k)$ symmetry blocks.

1. **Verified dense diagonalization in $(S^z, k)$ symmetry blocks:** The largest symmetry block
   at $S^z = 0$ has dimension $\approx \binom{L}{L/2}/(L/2)$ ($20$ at $L = 8$ and $1{,}620$ at
   $L = 16$), with $O(d^3)$ eigensolve cost and $O(d^2)$ storage per block. This easily covers
   $n_0 = 8$ ($2n_0 = 16$ sites) across all five staggered fields $`h \in \{1, 3/4, 1/2, 7/20, 1/4\}`$,
   using interval enclosures for the momentum-block matrix entries and a priori IEEE binary64
   rounding bounds on the eigenvector residual and orthogonality defects. At $n_0 = 10$ ($2n_0 = 20$
   sites), the largest block reaches dimension $18{,}504$, making full dense verification
   memory-intensive. **Chosen route for $n_0 = 8$.**
2. **Large-field perturbation around the Néel product state:** Perturbation theory around $h = \infty$
   scales independently of chain length $L$, but $h \le 1$ is not in the weak-coupling regime
   relative to the unit Heisenberg exchange.
3. **Convergent cluster expansion:** A low-temperature polymer expansion around the staggered Néel
   state could bound $\log Z_L(\beta)$ uniformly in $L$ at large $h$, but deriving explicit
   rigorous convergence thresholds down to $h = 1/4$ is unnecessary when $n_0 = 8$ already lies
   well inside the admissible region.
4. **Partial Krylov spectra (`KrylovKit`):** Useful for numerical seed exploration at $L = 20$
   ($n_0 = 10$) and weaker fields ($`h \in \{1/5, 3/20, 1/10\}`$), but cannot certify partition
   functions without a rigorous lower bound on all omitted eigenvalues.
5. **Coupled half-length seeds with Rayleigh–Ritz lower bounds (`RitzBounds`):** By the exact
   coupling identity and $P_{\mathrm{s}}(n_0, \beta_0) \le 1$ (even $n_0$, reflection positivity),
   ```math
   1 - P_{\mathrm{s}}(n_0, \beta_0) \le 1 - \frac{Z_{2n_0}(\beta_0)^-}{Z_{n_0}(\beta_0)^2}, \qquad
   1 - P_\tau(2n_0, \beta_0) \le 1 - \frac{Z_{2n_0}(2\beta_0)^-}{Z_{n_0}(\beta_0)^4},
   ```
   so the doubled ring $2n_0$ only needs a rigorous *lower* bound on $Z_{2n_0}$ from
   Courant–Fischer Rayleigh–Ritz upper bounds on its low-lying levels in selected symmetry blocks,
   while $n_0$ gets a complete verified spectrum.
   - At $n_0 = 10$ ($2n_0 = 20$ sites) on the unblocked one-site model (real symmetric blocks of
     dimension up to $26{,}272$, ~40 s/point), the coupled thermal defect pays $P_{\mathrm{s}}(10,
     2\beta_0) P_\tau(10, \beta_0)^2$, giving only modest gains over $n_0 = 8$ at $h \ge 7/20$
     and failing to beat $n_0 = 8$ at $h = 1/4$ or to close at $h = 3/20$.
   - At $n_0 = 12$ ($2n_0 = 24$ sites), the unblocked one-site model has $2^{23} \approx 8.4 \times
     10^6$ states per parity sector, exceeding our 3.5 GB worker memory cap during orbit
     enumeration. Using the two-site U(1) cell blocking `BLOCKING` instead reduces the largest
     sector ($q = 0$) to $\binom{24}{12} = 2{,}704{,}156$ states (12 cell momenta, max block
     dimension $225{,}351$, peak RAM $\approx 2.8$ GB, ~5 min/point). Because the blocked cell
     model has no charge-preserving reflection, momenta $0 < k < \pi$ are complex Hermitian; adding
     complex Hermitian support to core `RitzBounds` (four real sparse/dense products, no complex
     BLAS) and `blocking` to `coupled_seed_bounds` unlocks $n_0 = 12$ directly. Verified 8- and
     10-site gaps bridge $L \in \{8, 10\}$ so every certificate retains $L_0 = 8$. **Chosen route
     for tightening $`h \in \{1, 3/4, 1/2, 7/20, 1/4\}`$ and certifying $h = 3/20$.**

## Outcome

Route 1 certified all five target fields $`h \in \{1, 3/4, 1/2, 7/20, 1/4\}`$ at seed length
$n_0 = 8$ from complete verified 8- and 16-site spectra. The certificates were first produced by a
model-local block builder and enclosure (two-site translation momentum and $S^z$ blocks). They are
now produced by the shared core pipeline (`GapCertificates.certify_gap`) on the one-site
rotated-frame model. The seed spectra are split by blocking into two-site cells, where the
rotated frame conserves the U(1) cell charge $S^z_a - S^z_b$; this is the same reduction as
route 1. Exploratory 20-site scans ($n_0 = 10$), with partial Krylov spectra for large blocks,
identified stronger numerical candidate seeds down to $h = 3/20$.

Route 5 succeeded for all six fields $`h \in \{1, 3/4, 1/2, 7/20, 1/4, 3/20\}`$ at $n_0 = 12$
($2n_0 = 24$ sites, 12 two-site cells, $|q| \le 1$, 8 levels in $q = 0$ and 4 in $q = \pm 1$),
with verified 8- and 10-site finite bridges preserving $L_0 = 8$:
- $h = 1$: $(12, 7)$, $\Delta_L \ge 1.302128$ (was $1.148970$);
- $h = 3/4$: $(12, 57/8)$, $\Delta_L \ge 1.025472$ (was $0.890950$);
- $h = 1/2$: $(12, 29/4)$, $\Delta_L \ge 0.709312$ (was $0.594821$);
- $h = 7/20$: $(12, 15/2)$, $\Delta_L \ge 0.484757$ (was $0.383520$);
- $h = 1/4$: $(12, 63/8)$, $\Delta_L \ge 0.308366$ (was $0.214491$);
- $h = 3/20$: $(12, 9)$, $\Delta_L \ge 0.079405$ (new, below the $n_0 = 8$ and coupled $n_0 = 10$
  thresholds).
At $h = 1/8$, the coupled $n_0 = 12$ seed fails to close in the admissible region (consistent with
the $h^{2/3}$ correlation-length scaling in `METHOD.md`).
