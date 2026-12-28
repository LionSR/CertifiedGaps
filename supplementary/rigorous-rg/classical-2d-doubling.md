# The two-purity doubling criterion for a two-dimensional classical model

Feasibility memo (2026-12-28). Evidence levels are marked: **Lean** (kernel-checked),
**scratch Lean** (checked once with `lake env lean`, file not in the repository),
**floating point** (not certified), **inference**, **unverified**.

## 1. Candidate theorem

Nearest-neighbor model on the torus $`\mathbb{Z}_L \times \mathbb{Z}_M`$ with positive site
weight and real symmetric bond weight matrices $W_h$ (within a row) and $W_v$ (between rows).
Then $`Z(L, M) = \mathrm{Tr}\, T_L^M = \mathrm{Tr}\, S_M^L`$ with real symmetric row and column
transfer matrices $`T_L = D^{1/2} W_v^{\otimes L} D^{1/2}`$, $S_M$ likewise. Put

```math
P_{\mathrm{s}}(L, M) = \frac{Z(2L, M)}{Z(L, M)^2}, \qquad P_\tau(L, M) = \frac{Z(L, 2M)}{Z(L, M)^2}.
```

**Statement.** Let $L_0, M_0$ be even, $`\varepsilon_{\mathrm{s}} \ge 1 - P_{\mathrm{s}}(L_0, M_0)`$,
$`\varepsilon_\tau \ge 1 - P_\tau(2L_0, M_0)`$, with $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ in the
admissible region of the doubling recurrence. Then for every even $L \ge L_0$ the eigenvalue
$\lambda_0(L)$ of $T_L$ of largest modulus is simple, and every other eigenvalue satisfies
$`\log|\lambda_0(L)| - \log|\lambda_i(L)| > m_{\mathrm{cert}}`$, where $m_{\mathrm{cert}}$ is
`certified_gap_bound(εₛ, εₜ, M₀).bound`. The seed uses three tori: $L_0 \times M_0$,
$2L_0 \times M_0$, $2L_0 \times 2M_0$ (not $L_0 \times 2M_0$).

Remarks.

- Dictionary: $n \leftrightarrow L$, $\beta \leftrightarrow M$, spectrum
  $E_i(L) = -\log|\lambda_i(L)|$ over the nonzero eigenvalues, so $Z(L, M) = \sum_i e^{-M E_i(L)}$
  for even $M$. If $W_v$ is positive semidefinite (Ising: $W_v$ has eigenvalues
  $2\cosh K, 2\sinh K$, so $T_L$ is positive definite for $K > 0$; floating-point check in the
  script), $M_0$ may be odd.
- What is needed is symmetry of both transfer matrices plus even sizes; positivity is needed only
  for odd sizes. For a classical nearest-neighbor model the symmetry is automatic from symmetric
  bond weights (**inference**: reflection positivity in the quantum case is what makes the
  spatial transfer matrix of the Trotter network self-adjoint).
- Consequence (**inference**, standard, not formalized): on the infinite cylinder of any even
  circumference $L \ge L_0$, truncated correlations of row observables decay as
  $e^{-m_{\mathrm{cert}} r}$ along the cylinder, uniformly in $L$; so any limit $L \to \infty$ of
  these states has inverse correlation length $\ge m_{\mathrm{cert}}$ in that direction.
  Uniqueness of the Gibbs state is not claimed.

## 2. What the Lean formalization gives

The abstract chain (`code/lean/CertifiedGaps/PurityCriterion.lean`, `Chain.lean`) takes a finite
spectrum `E : (L : ℕ) → ι L → ℝ`, `partitionFunction E L β = ∑ exp (-(β * E L m))` for real `β`,
and one hypothesis, `HasSpatialMomentBounds E n₀`: for **every real** `β > 0` the function
`L ↦ Z L β` satisfies `SpatialMomentBounds` (three inequalities at even lengths:
$Z_{2n} \le Z_n^2$, the squaring inequality, $Z_q \le Z_p^{q/p}$). The thermal direction needs
nothing beyond the finite spectrum. No continuity in `β` is used.

- **Apply verbatim (Lean):** `HasMomentForm`, `HasMomentForm.spatialMomentBounds`,
  `Transfer.hasMomentForm_of_trace_pow` (with `T` $= S_M^2$, positive semidefinite, giving the
  moment form of $L \mapsto Z(L, M)$ from length 2), `GapGT`, `gapGT_of_thermalPurity`,
  `thermalPurity_le_one`, `one_sub_thermalPurity_two_mul_le`, `spatialPurity_two_mul`,
  `thermalPurity_four_mul`, `exists_dyadic_window`, the scalar recurrence lemmas.
- **Do not apply verbatim:** every theorem with the hypothesis `HasSpatialMomentBounds`
  (`doubling_step`, `thermalPurity_ge_of_window`, `doubling_of_coefficient`,
  `purities_ge_coefficientDefect`, `gapGT_of_coefficient`, `gapGT_of_seeds`, `gapGT_of_purities`,
  `purities_ge_chain`, `gapGT_of_chain`). For non-integer $\beta$,
  $`\mathrm{Tr}\, T_L^\beta`$ is not a torus partition function and has no column transfer
  matrix; whether the moment inequalities hold there is unknown (not tested).
- **Discrete variant (scratch Lean):** the proofs use the moment inequalities only at $\beta$
  and $2\beta$ along $\beta_0 2^k$. Restating the eight theorems above with the hypothesis
  `∀ k, SpatialMomentBounds (fun L ↦ partitionFunction E L (β₀ * 2 ^ k)) n₀` and leaving the
  proof bodies otherwise unchanged compiles, as does the specialization
  `massGT_of_chain`: for `lam L i > 0`, `torusZ lam L M = ∑ i, lam L i ^ M` and
  `∀ k, HasMomentForm (fun L ↦ torusZ lam L (M₀ * 2 ^ k)) L₀`, a chain certificate from the two
  seed inequalities gives `GapGT (fun i ↦ -log (lam L i)) (log r / M₀)` for even `L ≥ L₀`
  (axioms `propext`, `Classical.choice`, `Quot.sound`; 7 s). About 370 lines, almost all copied.
- **Not formalized:** the classical model (the torus network, $`\mathrm{Tr}\, T_L^M =
  \mathrm{Tr}\, S_M^L`$, symmetry of $T_L$, $S_M$); an odd-length variant; the correlation
  statement. `CubeCriterion.lean` is index-discrete but written for $2+1$ dimensions and was not
  examined for reuse.

## 3. Diagnostics (floating point, not certified)

`code/rigorous-rg/scripts/torus_doubling_ising.jl` (4 min, one thread): Ising weight
$`\exp(K \sum s_i s_j + h \sum s_i)`$; $Z$ from $`\mathrm{Tr}\, T_w^M`$ for $w \le 14$ (any $h$) and
from Kaufman's finite-torus formula ($h = 0$; agrees with the trace to $3 \times 10^{-14}$ in
$\log Z$ for $w \le 10$, $M \le 12$). The recurrence is evaluated by the rigorous
`certified_gap_bound`, but on floating-point defects. Best seed = largest $m_{\mathrm{cert}}$ over
even $L_0 \le 6$, $M_0 \le 32$. Reference: Onsager $1/\xi = -\log\tanh K - 2K$ ($h = 0$); for
$h \ne 0$, $\log(\lambda_0/\lambda_1)$ of $T_6$ and $T_{14}$ (the theorem bounds the minimum over
even $L \ge L_0$; among the widths 6, 8, 12, 14 the smallest value is at 6 in every row).

| $K$ | $h$ | reference | best seed $(L_0, M_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | $m_{\mathrm{cert}}$ | ratio |
|---|---|---|---|---|---|---|---|
| 0.20 | 0 | 1.2227 | (6, 6) | 1.9e-3 | 3.6e-3 | 0.775 | 0.63 |
| 0.30 | 0 | 0.6334 | (6, 7) | 5.0e-2 | 3.9e-2 | 0.252 | 0.40 |
| 0.35 | 0 | 0.3895 | none for $L_0 \le 6$; (8, 10) by Kaufman | 9.1e-2 | 5.6e-2 | 0.113 | 0.29 |
| 0.40 | 0 | 0.1677 | none for $L_0 \le 7$; (16, 24) by Kaufman | 1.4e-1 | 4.2e-2 | 0.030 | 0.18 |
| 0.50, 0.60, 0.80 | 0 | (doublet) | none; both defects $\to 0.500$ | | | | |
| 0.40 | 0.10 | 0.883 / 0.994 | (6, 6) | 1.1e-2 | 1.2e-2 | 0.536 | 0.61 |
| 0.4407 | 0.10 | 0.975 / 1.165 | (6, 6) | 6.5e-3 | 4.7e-3 | 0.657 | 0.67 |
| 0.50 | 0.10 | 1.090 / 1.462 | (6, 7) | 1.5e-3 | 1.9e-4 | 0.824 | 0.76 |
| 0.60 | 0.10 | 1.167 / 1.999 | (6, 8) | 2.1e-4 | 7.1e-7 | 0.973 | 0.83 |
| 0.80 | 0.10 | 1.195 / 2.789* | (6, 12) | 1.3e-6 | $\le$ 1e-9 | 1.070 | 0.90 |
| 0.4407 | 0.05 | 0.515 / 0.803* | (6, 8) | 5.1e-2 | 6.3e-3 | 0.267 | 0.52 |
| 0.50 | 0.05 | 0.552 / 1.123* | (6, 9) | 1.8e-2 | 2.6e-4 | 0.365 | 0.66 |
| 0.60 | 0.05 | 0.584 / 1.363* | (6, 13) | 1.3e-3 | 5.1e-7 | 0.459 | 0.79 |
| 0.80 | 0.05 | 0.598 / 1.394* | (6, 21) | 8.1e-6 | $\le$ 1e-9 | 0.525 | 0.88 |

Ratio = $m_{\mathrm{cert}}$ / (Onsager, or the $T_6$ value). `*`: $T_{12}$ and $T_{14}$ differ by
more than 1%, the width-14 value is not the infinite-width mass. With odd $L_0 = 7$ (needs the
positive-definite variant) the bounds are 7–31% larger, and $K = 0.35$, $h = 0$ becomes
admissible ((7, 10), $m_{\mathrm{cert}} = 0.073$).

- **Ordered phase, $h = 0$:** the criterion fails, as it must. $Z(2L, M)/Z(L, M)^2 \to 2/4$, both
  defects are $0.5000$ for all $L_0 \le 64$, $M_0 \le 256$ (Kaufman), and
  $\lambda_0, \lambda_1$ of $T_L$ are asymptotically degenerate ($\log$ ratio $5 \times 10^{-5}$
  at $K = 0.6$, $w = 14$).
- **With a field at low temperature** the lowest excitation of a narrow cylinder is the
  opposite-magnetized state, at about $2hL$; the uniform bound cannot exceed that level at
  $L = L_0$, so it reflects $L_0$ and not the infinite-plane mass.
- **Scaling with $\xi$ ($h = 0$, Kaufman, $K = 0.20, \ldots, 0.44$, $\xi$ up to 364):** the
  smallest admissible seed is $L_0 \approx 2.5\,\xi$, $M_0 \approx 4\,\xi$, with
  $m_{\mathrm{cert}} \approx 0.07$–$0.3/\xi$ ($L_0$ scanned in steps of $\xi/4$). At $L_0 = M_0 = 10\,\xi$, $m_{\mathrm{cert}}\,\xi = 0.74$;
  at $20\,\xi$, $0.85$; at $L_0 = 40\,\xi$, $M_0 = 24\,\xi$ (largest $M_0$ scanned), $0.86$. These
  three ratios are the same for all $K \ge 0.30$ to two digits. The seed torus is
  $2L_0 \times 2M_0$, so the linear size is $5$–$8\,\xi$ at least and $20\,\xi$ for 74%.

## 4. What this gives and does not give

- One finite computation gives a mass bound for all larger even widths, with a proved
  inequality at every doubling step. It is not a truncating tensor RG: no tensor is
  coarse-grained, two scalars are propagated, and nothing is truncated.
- It cannot reach the critical point: the seed must be several $\xi$ wide, and the cost of an
  exact torus is exponential in $`\min(2L_0, 2M_0)`$. With transfer matrices of width
  $\le 16$–$20$ this means $\xi \lesssim 3$ lattice spacings (**inference** from the scaling
  above; for $h = 0$, $K \lesssim 0.35$).
- It gives no free energy and no statement in a symmetry-broken phase without a field. A
  sector-restricted version (`ProjectedCriterion/`) was not examined.
- If $e^{2K}$ and $e^{2h}$ are rational, $Z(L, M)$ is a rational number computable in exact
  integer arithmetic, so seed enclosures need no floating point (**inference**; not implemented).
- Related: the finite-volume "constructive criteria" of Dobrushin and Shlosman (complete
  analyticity checked on a finite box, some by computer) also turn a finite computation into
  exponential decay. **Unverified**: cited from memory, references not checked, and I did not
  check whether explicit mass bounds for the Ising model in a field exist in that literature.

## 5. Recommendation

Worth a small, bounded effort, not a major one. The theorem and its Lean variant are nearly
free (a 370-line variant of existing proofs plus a classical torus model, the second being the
real work). For zero-field Ising the result is weaker than Onsager's formula and of no
independent interest except as a test. Candidates where no exact solution exists:

1. Ising in a field, e.g. $K = K_c$, $h = 1/10$ or $K = 1/2$, $h = 1/10$: seeds
   $(6, 6)$–$(6, 7)$, i.e. $12 \times 12$ to $12 \times 14$ tori, $m_{\mathrm{cert}} \approx 0.66$–$0.82$
   in floating point. Existence of a mass gap for $h \ne 0$ is a known theorem (**unverified**
   citation: Lee–Yang based proofs); the new content would be an explicit certified number.
2. 3-state Potts in the disordered phase or in a field: local dimension 3 limits $2L_0$ to
   about 10–12, so $\xi \lesssim 2$ (**inference**, not tested).

Before investing: check the Dobrushin–Shlosman literature for existing explicit bounds, and
decide whether a certified mass at correlation length $\le 3$ is a result one wants to state.
