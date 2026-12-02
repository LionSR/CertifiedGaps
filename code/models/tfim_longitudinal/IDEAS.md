# Transverse-field Ising model with longitudinal field: route analysis

Each unit cell is a single spin-1/2 site. The single-cell reflection theorem requires an even seed length $n_0$; odd $n_0$ values serve only as diagnostics.

## Candidate routes

1. **Free fermions.** Only the $h = 0$ limit is solvable by Jordan–Wigner transformation into free fermions. For $h > 0$, the longitudinal field breaks $\mathbb{Z}_2$ fermion parity and renders the chain non-integrable (giving $E_8$ meson confinement in the ferromagnetic phase), so the $h = 0$ formula is used solely as a numerical cross-check.
2. **Cluster expansions or transfer-operator contraction.** High-field or strong-coupling expansions could reach large $n_0$, but require proved remainder bounds not yet implemented in the core library. Since a longitudinal field opens a substantial gap across the phase diagram, small rings are expected to suffice.
3. **Translation-resolved complete spectra with verified enclosures (chosen for $n_0 = 6$).** For $h > 0$, $\mathbb{Z}_2$ spin-flip parity is broken, and spatial reflection exchanges momentum $`k`$ with $`-k`$ (giving an independent parity only at $`k = 0, \pi`$). We therefore block-diagonalize $`H_L`$ into translation momentum sectors of dimension $`\approx 2^L / L`$ and enclose the complete spectrum of each block with verified residual, orthogonality, polar-factor and Weyl bounds under explicit IEEE binary64 rounding-error allowances (now the shared core pipeline `certify_gap`, which also uses $`A_{-k} = \overline{A_k}`$ to build only $0 \le k \le L/2$).
4. **Coupled half-length seeds with Rayleigh–Ritz lower bounds at $n_0 = 10$ (chosen for tightening small-$h$ / $E_8$ bounds and certifying $h = 1/40$).** Using the exact coupling identity and $P_{\mathrm{s}}(10, \beta_0) \le 1$ (even $n_0$, reflection positivity),
   ```math
   1 - P_{\mathrm{s}}(10, \beta_0) \le 1 - \frac{Z_{20}(\beta_0)^-}{Z_{10}(\beta_0)^2}, \qquad
   1 - P_\tau(20, \beta_0) \le 1 - \frac{Z_{20}(2\beta_0)^-}{Z_{10}(\beta_0)^4},
   ```
   the 10-site ring ($2^{10} = 1{,}024$ states) gets a complete verified spectrum, while $Z_{20}^-$ comes from rigorous Rayleigh–Ritz upper bounds (`CertifiedGaps.RitzBounds.partial_ring_spectrum`) on the low levels of all 11 real symmetric momentum blocks of the 20-site ring (max dimension $52{,}488$, ~38 s/point, peak RSS 1.5 GB). Verified gaps of the 6- and 8-site rings bridge $L \in \{6, 8\}$, preserving $L_0 = 6$ for every certificate. At $n_0 = 12$ ($2n_0 = 24$), the absence of a conserved charge yields $2^{24} \approx 1.68 \times 10^7$ states in one sector (exceeding our 3.5 GB worker memory cap), so $n_0 = 10$ is the optimal coupled scale.

## Outcome

The even seed length $n_0 = 6$ (requiring complete spectra of $6$- and $12$-site rings, with maximum sector dimension $352$ at $L = 12$) produced admissible seeds at all 30 grid points $(g, h)$, certifying uniform spectral gaps across the entire parameter grid without needing larger rings (see [`README.md`](README.md)).

The route was later re-implemented on the shared core (`RingModel` in the physical frame, `certify_gap` per point) at the same seeds; the core enclosures are tighter, so every seed defect decreased and all 30 points remain certified (see [`METHOD.md`](METHOD.md)).

Route 4 succeeded for 18 parameter points at $n_0 = 10$ ($2n_0 = 20$ sites, 11 real symmetric
momentum blocks, 8 levels per block, peak RSS 1.49 GB):
- Twelve existing grid points were tightened while keeping $L_0 = 6$ via verified $L \in \{6, 8\}$
  finite bridges, including a $3.91\times$ jump at the $E_8$-line point $(1, 1/20)$
  ($0.076338 \to 0.298751$), $+95.8\%$ at $(3/2, 1/20)$ ($0.169181 \to 0.331220$), and $+70.6\%$
  at $(1, 1/10)$ ($0.504297 \to 0.860246$).
- Six new smaller-$h$ points were certified: the entire $h = 1/40$ column for
  $`g \in \{1/4, 1/2, 3/4, 3/2, 2\}`$ ($L_0 = 6$ for $g \ge 3/4$, and $L_0 = 10$ for
  $g \in \{1/4, 1/2\}$ where the finite-volume false-vacuum splitting $2Lh$ at $L = 6, 8$ lies
  below the $L \ge 10$ bound) plus the $E_8$-line point $(1, 3/100)$ ($\Delta_L \ge 0.046957$,
  $L_0 = 6$). At $(1, 1/40)$, the coupled $n_0 = 10$ seed fails to close.
- The unconditional Lean showcase point $(1/4, 1/20)$ and all 30 original $n_0 = 6$ certificates
  (Lean inputs) retain every certified number unchanged.
