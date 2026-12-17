# Candidate routes: dimerized spin-1 Heisenberg ring

Grouping adjacent spin-1 sites joined by a weak bond $1 - \delta$ into a two-spin unit cell
(dimension $3^2 = 9$) yields a translation-invariant ring of $L$ cells coupled by strong bonds
$1 + \delta$. At $L = 6$ cells ($12$ spins, Hilbert-space dimension $3^{12} = 531{,}441$), the
largest unreduced $S^z$ block has dimension $73{,}789$; exploiting two-site translation, spatial
reflection, and spin-flip symmetries reduces the largest block to dimension $11{,}596$, which can
be diagonalized densely. Within a 6-cell ($12$-spin) ring ceiling, the available seed sizes are
$n_0 = 2$ cells (requiring $2$ and $4$ cells) and $n_0 = 3$ cells (requiring $3$ and $6$ cells),
whereas $n_0 = 4$ cells would require a $16$-spin ring ($3^{16} = 43{,}046{,}721$ states).

## Candidate routes

1. **Reflected unit-cell RP identity and positive cell-transfer factorization ($X_\beta = K K^*$):**
   In the Cartesian spin-1 basis ($G_\alpha = i S^\alpha$ real and antisymmetric), every bond
   satisfies $`-J\,\mathbf{S}_i\cdot\mathbf{S}_j = J \sum_\alpha G_\alpha \otimes G_\alpha`$ with
   $J > 0$. Inside a two-spin cell $(a, b)$, the weak bond $`o = (1 - \delta)\,\mathbf{S}_a\cdot\mathbf{S}_b`$
   is real symmetric and swap-invariant ($`F = P`$), while the strong inter-cell bond satisfies
   $`-h = (1 + \delta)\sum_\alpha C_\alpha \otimes F \overline{C_\alpha} F`$ with $C_\alpha = I \otimes G_\alpha$.
   Crucially, because both incident bonds at any single site insert the exact same real matrices
   $G_\alpha$, the single-site event trace kernel $F_{\mathrm{site}}(a, u)$ is real and symmetric.
   Cutting the ring at the strong bonds and integrating out the weak intra-cell bond history $u$
   expresses the cell transfer kernel as $`X_\beta(a, b) = \int F_{\mathrm{site}}(a, u) F_{\mathrm{site}}(u, b)\,d\mu_-(u) = (K K^*)(a, b)`$.
   Thus $X_\beta$ is positive semidefinite (not merely self-adjoint), so all of its eigenvalues are
   nonnegative and the spatial squaring and moment-interpolation inequalities hold for **odd**
   $n_0 = 3$ cells as well as even $n_0 = 2$. **Chosen theoretical route.**
2. **Verified dense diagonalization with exact integer dihedral projectors:** In the $S^z$ product
   basis, every off-diagonal exchange matrix element of the spin-1 Heisenberg bond is equal to the
   bond coupling $J_j$ (the $\sqrt{2}$ ladder factors cancel the $1/2$), so $\mathrm{den}(\delta)\cdot H_L$
   is an exact symmetric integer matrix. For cell counts $`L \in \{2, 3, 4, 6\}`$, twice every cosine
   $2\cos(2\pi k r / L)$ in the real dihedral (translation + reflection) character projector is an
   exact integer. We can therefore verify projector symmetry, idempotence, and exact rank over
   $\mathbb{Z}$ on every permutation orbit, bound the distance from the floating-point orthonormal
   basis to the exact projector range, and enclose all block eigenvalues via polar-factor/Weyl
   bounds. **Chosen computational route.**
3. **Strong-dimer cluster expansion around $\delta = 1$:** A convergent low-temperature polymer
   expansion around decoupled spin-1 singlets at $\delta = 1$ could reach larger $n_0$ at smaller
   $\delta$, but deriving explicit finite-temperature remainder bounds is not needed to certify
   $\delta = 9/10$ and $\delta = 7/10$.

## Coupled odd seed at $\delta = 9/10$ (route memo, 2026-12-03)

The $\delta = 9/10$ certificate uses $n_0 = 2$ cells, although the floating-point scan
(`results/scan_d9.json`) finds the direct odd seed $(3, 19/4)$ with a bound near $0.891$. The
direct seed needs the complete verified spectrum of the 6-cell ring ($9^6 = 531{,}441$ states,
real blocks up to $11{,}596$, 7–10 GB as for $\delta = 7/10$), beyond a 3.5 GB budget.

- **Route A (chosen): coupled seed at $n_0 = 3$.** The core `coupled_seed_bounds` needs the
  complete verified spectrum of the 3-cell ring (729 states) and only lower bounds on
  $Z_6(\beta_0)$ and $Z_6(2\beta_0)$, which rigorous Rayleigh–Ritz upper bounds on the lowest
  levels of the sparse 6-cell blocks give (core `RitzBounds.partial_ring_spectrum`; memory is a
  few Lanczos vectors per block). The coupled thermal defect is
  $1 - Z_6(2\beta_0)/Z_3(\beta_0)^4 \approx \varepsilon_\tau + 2\varepsilon_{\mathrm{s}}$; its bound
  $P_{\mathrm{s}}(3, \beta_0) \le 1$ holds for the odd length because the cell transfer operator
  is positive, $X_\beta = K K^* \ge 0$ (the same `positive_transfer` reference as $\delta = 7/10$).
  With the scan's exact defects,
  $\varepsilon_\tau^{\mathrm{coupled}} = 1 - (1 - \varepsilon_\tau)(1 - \varepsilon_{\mathrm{s}})^2$
  gives a float estimate of $0.747$ at $\beta_0 = 9/2$ (versus $0.5288$),
  if the Ritz bounds capture the one-triplet band (18 states near $E_0 + 1.8$, weight
  $\approx 18 e^{-8}$ at $\beta_0 = 9/2$). Cost: the 6-cell blocks once (sparse), a handful of
  Lanczos levels per block in the sectors $|q| \le 2$, and the ground level elsewhere.
  The seed covers every even $L \ge 4$; the ring $L = 2$ (81 states) is bridged by its verified
  gap, as in `two_leg_tfim`, so the row keeps $L_0 = 2$.
- **Route B: direct seed $(3, 19/4)$.** Better bound ($0.891$), but needs an upper bound on
  $Z_6$ as well, i.e. all $531{,}441$ levels; not feasible in the budget.
- **Route C: $n_0 = 4$ cells.** The 8-cell ring has $9^8 \approx 4.3 \times 10^7$ states; even
  partial Lanczos on its blocks exceeds the budget. Not pursued.
- **$\delta = 7/10$ and below.** Already at $n_0 = 3$; a larger seed needs 8 cells (Route C).

## Outcome

Combining Route 1 and Route 2 certified $\delta = 9/10$ at the even seed $(n_0, \beta_0) = (2, 7/2)$
($\Delta_L \ge 0.528801949327$ for even $L \ge 2$ cells) and $\delta = 7/10$ at the odd seed
$(n_0, \beta_0) = (3, 17/4)$ ($\Delta_L \ge 0.218794169839$ for even $L \ge 3$ cells), using exact
integer dihedral projectors across all 79 blocks of the 12-spin ring (`METHOD.md`). Within the
6-cell ($12$-spin) ring cap, $\delta = 3/5$ and $\delta = 1/2$ do not yet reach the admissible
region; finite-size energy-defect extrapolations place their first admissible seeds near $n_0 \approx 5$
and $n_0 \approx 7$ cells ($20\text{--}28$ spins).

**Update (core consolidation).** Route 2 is now the shared core pipeline for both points: the
cell ring in the $S^z$ basis with spin $b$ rotated by $\pi$ about $y$ is reflection positive with
the cell swap and conserves the cell charge $z_a - z_b$, so `certify_gap` splits it into charge,
momentum and flip-parity blocks and certifies $\Delta_L \ge 0.528802288$ ($\delta = 9/10$) and,
with the odd seed passed as `positive_transfer`, $\Delta_L \ge 0.218793170$ ($\delta = 7/10$). The
local dihedral projectors and enclosure were removed. Without a lattice-reflection reduction the
core's 6-cell blocks include complex ones of dimension $11{,}596$, so the run takes 109 min and
a 22 GB peak footprint (17 min before), and the $\delta = 7/10$ bound is about $10^{-6}$ looser.

**Update (coupled odd seeds, 2026-12-03).** Route A works: the Rayleigh–Ritz bounds of the
6-cell ring take about 2 min and 1.5 GB per point and lose nothing visible against the
floating-point complete spectrum. Certified: $\delta = 9/10$ at $(3, 9/2)$ with
$\Delta_L \ge 0.747441721$ (from $0.528802288$), and the new point $\delta = 4/5$ at $(3, 33/8)$
with $\Delta_L \ge 0.330780087$, both for every even $L \ge 2$ cells with the verified
2-cell gap as bridge. At $\delta = 7/10$ a coupled seed is not useful: with the stored
direct defects, $\varepsilon_\tau + 2\varepsilon_{\mathrm{s}} \approx 0.28$ is outside the
admissible region (estimate, not run).
