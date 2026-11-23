# Heisenberg ladder: route analysis

Lengths count rungs (two spin-1/2 sites, $d = 4$ per unit cell). In this document, "threshold" refers to the coupling threshold reached by the finite-size seed grid ($n_0 \le 4$), not the physical gap-closing coupling of the ladder.

## Candidate routes

1. **Closed forms.** At zero leg coupling, $Z_n(\beta) = (e^{3\beta J_\perp/4} + 3e^{-\beta J_\perp/4})^n$ exactly. With non-zero leg coupling, the isotropic ladder is neither commuting nor free-fermionic (Jordan–Wigner transformation leaves four-fermion interactions), so the independent-rung point serves only as a reference limit.
2. **Convergent expansions.** A strong-rung linked-cluster or polymer expansion could bound $\log Z_{2n} - 2\log Z_n$ exponentially in $n$ at a cost determined by the expansion order rather than $n$. However, certifying moderate couplings ($J_\perp \approx 2.5\text{–}4$) requires a proved convergence majorant and wrapping remainder that are not currently implemented.
3. **Transfer operator.** After the checkerboard rotation, all cross-cell bond factors are real, making a Trotterized transfer kernel entrywise positive. However, the transfer-matrix dimension grows exponentially with the number of Trotter slices, and reflection positivity guarantees self-adjointness rather than an explicit Birkhoff contraction rate.
4. **Perturbation from independent rungs.** Applying Weyl's inequality around the independent-rung limit bounds $\log Z_n$ with an error extensive in $n$. While this costs $O(1)$ at any $n$, the extensive error destroys the bulk cancellation between purities. As proved in [`METHOD.md`](METHOD.md), the naive independent-rung norm sandwich **fails for every $n$ and $\beta$ when $0 < J_\perp \le 4$**, even with centered leg bonds. By contrast, the same operator-norm bound is useful *locally* in $J_\perp$ to continue a certified seed across a small interval $|J_\perp - J_*| \le \delta$.
5. **Smaller seeds.** The identity $P_\tau(2n, \beta) = P_{\mathrm{s}}(n, 2\beta) P_\tau(n, \beta)^2 / P_{\mathrm{s}}(n, \beta)^2$ is exact, but bounding $P_\tau(2n, \beta)$ via the numerator still requires $P_{\mathrm{s}}(n, 2\beta)$—which depends on $Z_{2n}(2\beta)$—so it does not eliminate the largest ring without an independent bound on $P_{\mathrm{s}}(n, 2\beta)$. Odd seed lengths $n_0$ are not directly covered by the single-cell reflection theorem, so 10-rung traces cannot be used for an $n_0 = 5$ seed without an additional odd-$`n_0`$ bridge.
6. **Symmetry-resolved complete spectra (chosen).** We block-diagonalize by total magnetization, rung momentum, leg exchange, and spin inversion, with exact multiplicities from spin flip and complex conjugation. Verified eigenvalue enclosures (interval matrix entries, residual and orthogonality bounds, and Weyl's inequality) are computed for $2$, $4$, and $8$ rungs, supplemented by exploratory floating-point scans up to $10$ rungs (largest block dimension $8{,}398$). The first implementation used its own block builder in the unrotated $\mathrm{SU}(2)$ basis; the certificate now runs entirely through the shared core pipeline in a uniform leg-rotated frame where the model is reflection positive with the cell reflection $\sigma^y \otimes \sigma^y$ and still conserves $S^z$ (see [`README.md`](README.md)).
7. **Variational sandwiches.** Rung-singlet or MPS trial states and Anderson cluster lower bounds control $E_0$, but do not bound the excited-state thermal contributions needed for partition function ratios.
8. **Coupled seeds at $n_0 = 6$ rungs with Rayleigh–Ritz lower bounds on the doubled ring (`RitzBounds`, chosen for $J_\perp = 2$ and tighter bounds).**
   The complete spectrum of the 12-rung (24-spin) ring is needed only for an *upper* bound on
   $Z_{12}(\beta_0)$ in $P_\tau(12, \beta_0) = Z_{12}(2\beta_0)/Z_{12}(\beta_0)^2$. By the exact
   coupling identity and reflection positivity at even $n_0 = 6$ ($P_{\mathrm{s}}(6, \beta) \le 1$),
   ```math
   P_{\mathrm{s}}(6, \beta) = \frac{Z_{12}(\beta)}{Z_6(\beta)^2}, \qquad
   P_\tau(12, \beta) = \frac{Z_{12}(2\beta)}{Z_6(\beta)^4}\, P_{\mathrm{s}}(6, \beta)^{-2}
     \ge \frac{Z_{12}(2\beta)}{Z_6(\beta)^4}.
   ```
   Both defects therefore require only an upper bound on $Z_6(\beta_0)$ (complete verified spectrum
   of the 6-rung / 12-spin ring, $4^6 = 4{,}096$ states, computed in seconds) and *lower* bounds on
   $Z_{12}(\beta_0)$ and $Z_{12}(2\beta_0)$. Rigorous Rayleigh–Ritz upper bounds on the low
   eigenvalues of sparse symmetry blocks of the 12-rung ring (`CertifiedGaps.RitzBounds`) provide
   those lower bounds without trusting the Lanczos eigensolver: omitted blocks or excited states
   only weaken the lower bound on $Z_{12}$.
   *Cost and scaling:* In the leg-rotated frame (`ladder_model`), the 12-rung ring ($2^{24}$ states)
   block-diagonalizes by charge ($S^z$, largest sector $\binom{24}{12} = 2.7 \cdot 10^6$), 12
   momenta (folded by lattice reflection to $0 \le k \le \pi$, making every block real symmetric),
   leg-exchange parity ($\mathbb{Z}_2$), and flip parity at $S^z = 0$ ($\mathbb{Z}_2$). The largest
   sparse blocks have dimension $\approx 5.6 \cdot 10^4$ ($k = 0, \pi$) to $\approx 1.1 \cdot 10^5$
   ($0 < k < \pi$), roughly half the size of the 24-spin dimerized Heisenberg chain (which lacks
   leg exchange). Low-temperature weight sits in $|S^z| \le 2$ (zero-, one-, and two-triplon
   sectors, since the bulk gap at $J_\perp = 2$ is $\approx 1.28$). Bounding 12–16 levels per block
   is affordable on a single thread in roughly 15–30 minutes per coupling. $n_0 = 8$ rungs
   (32 spins, $2^{32}$ states) remains outside `ring_blocks`.
   *Defect trade-off:* The coupled thermal bound pays $\varepsilon_\tau^{\mathrm{coupled}} \approx
   \varepsilon_\tau + 2\varepsilon_{\mathrm{s}}$. Using the extrapolation in
   `results/scans/extrapolation.json` at $J_\perp = 2$ ($\Delta_{10} \approx 1.282$,
   $\xi_{\mathrm{eff}} \approx 0.905$), the estimated defects at $n_0 = 6$, $\beta_0 \approx
   5.25\text{–}6$ are $\varepsilon_{\mathrm{s}} \approx 0.065\text{–}0.075$ and
   $\varepsilon_\tau^{\mathrm{coupled}} \approx 0.157\text{–}0.163$, inside the asymmetric
   admissible region of the doubling recurrence. The verified gap of the 4-rung ring (256 states)
   covers $L = 4$, extending the claim to every even $L \ge 4$ rungs. At $J_\perp = 3/2$, the
   extrapolation already requires $n_0 = 8$ even without coupling, so $n_0 = 6$ is not expected
   to close there. The same $n_0 = 6$ coupled route also promises substantially tighter bounds for
   the already-certified couplings ($J_\perp = 5/2, 3, 7/2, 4$), especially $J_\perp = 5/2$.

## Practical notes

- Running six 10-rung scans concurrently with dense complex intermediates exceeded 17 GiB of RAM with the original local block builder (since replaced by the core symmetry blocks, which `scripts/scan.jl` now uses). Scans should be run one or two at a time.
- The 10-rung exploratory scan outputs are stored in compact form ($\log Z$ grid and lowest 32 eigenvalues); full eigenvalue lists can be regenerated via `scripts/scan.jl` and are not required by any checker.

## Outcome

- Certified seeds at $n_0 = 4$ rungs for $J_\perp = 4$, $7/2$, $3$, $5/2$, and $163069/65536$, with local coupling continuation ($\delta = 10^{-4}$) around $J_\perp = 4, 7/2, 3$.
- All 128 grid seeds ($`n_0 \in \{2, 4\}`$, $\beta_0 = k/4$ for $k = 1, \dots, 64$) are rigorously rejected at $J_\perp = 326133/131072$ using lower defect enclosures and exact recurrence divergence witnesses. At $J_\perp = 2$ and $3/2$, the rejection is extended to all $\beta > 0$ using monotone temperature-window bounds and a low-temperature ground-energy tail.
- Exploratory floating-point scans up to 10 rungs find no admissible even seed at $J_\perp \le 2$. A two-point fit of the ground-energy splitting estimates that $n_0 \approx 6$ ($J_\perp = 2$) and $n_0 \approx 8$ ($J_\perp = 3/2$) would be needed, corresponding to $24$- and $32$-spin rings beyond dense exact diagonalization. Reaching those couplings will require convergent cluster expansions or transfer-operator methods.
- **Coupled seeds at $n_0 = 6$ rungs (route 8):** Using core `RitzBounds` (56 sparse real blocks in $|S^z| \le 2$, max dimension $104{,}006$, $16/16/10$ levels per block, $\approx 6.2$ minutes and $2.3$ GB RAM per coupling on 1 ARM thread) and `coupled_seed_bounds` with the verified 4-rung finite bridge certifies every even $L \ge 4$ rungs at six couplings:
  - improved existing bounds: $\Delta_L \ge 1.460162199$ ($J_\perp = 4$, up from $1.102404333$), $1.101673502$ ($7/2$, up from $0.778648931$), $0.747042053$ ($3$, up from $0.454189767$), and $0.388161529$ ($5/2$, a $9.15\times$ gain over $0.042434526$);
  - two new couplings below the $n_0 = 4$ certifiability threshold ($2.4882$): $\Delta_L \ge 0.192585381$ ($J_\perp = 9/4$, $\beta_0 = 4$) and $\Delta_L \ge 0.061368059$ ($J_\perp = 17/8$, $\beta_0 = 17/4$).
  Truncating the 12-rung Ritz bounds from $16/16/10$ to $8$ levels per block changes every optimal bound by less than $10^{-6}$.
- **Negative result for coupled $n_0 = 6$ at $J_\perp = 2$:** The actual 12-rung ground-energy mismatch is $\delta(6) = E_0(12) - 2E_0(6) \approx 0.02126$, which is $65\%$ larger than the two-point extrapolation ($0.01285$). Consequently the spatial defect reaches $\varepsilon_{\mathrm{s}} \approx 0.09375$ at $\beta = 9/2$, pushing the coupled thermal defect to $\varepsilon_\tau^{\mathrm{coupled}} \approx 0.20395$ (the coupled route requires $\varepsilon_{\mathrm{s}} \lesssim 0.084$ even at zero uncoupled thermal defect). Across $\beta \in [2, 8]$, no coupled $n_0 = 6$ seed closes at $J_\perp = 2$. Certifying `target-ladder-Jperp-2` therefore still requires either an uncoupled upper bound on $Z_{12}(\beta)$ (since the uncoupled pair $(0.094, \sim 0.03)$ lies well inside the admissible region), $n_0 = 8$ rungs, or a convergent cluster/transfer-operator bound.
