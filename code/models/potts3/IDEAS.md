# 3-state quantum Potts chain: route analysis

## Model and reflection positivity

The 3-state quantum Potts chain on a periodic ring of $L$ three-level sites ($d = 3$, local basis
$`\{|0\rangle, |1\rangle, |2\rangle\}`$) is

```math
H_L = -\sum_{j=1}^L \bigl(Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1}\bigr)
      - g \sum_{j=1}^L \bigl(X_j + X_j^\dagger\bigr),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i/3}$) and
$X|a\rangle = |a + 1 \bmod 3\rangle$. In the real computational basis, the bond term is diagonal,
$`h_{j,j+1} = -(3\delta_{\sigma_j,\sigma_{j+1}} - 1)`$, and the on-site transverse field is
real symmetric, $`o_j = -g (X_j + X_j^\dagger) = -g(3 P_{+,j} - I)`$.

The model is Kramers–Wannier self-dual with a continuous critical point at $g_c = 1$ (central
charge $c = 4/5$, correlation-length exponent $\nu = 5/6$). For $g > 1$ (paramagnetic phase) it
has a unique $S_3$-invariant ground state and a positive uniform spectral gap $\Delta(g) > 0$,
behaving as $\Delta(g) \sim 3g - 2$ at large $g$. For $0 \le g < 1$ the thermodynamic ground
state is threefold degenerate ($\mathbb{Z}_3$ symmetry breaking), so no uniform gap above a unique
ground state exists there.

**Exact reflection positivity without constant shift or frame change.** With the two real diagonal
rational matrices

```math
C_1 = \mathrm{diag}(1, -1/2, -1/2), \qquad C_2 = \mathrm{diag}(0, 1/2, -1/2)
```

and positive rational weights $w_1 = 2$, $w_2 = 6$, the bond satisfies

```math
-h = 2\, C_1 \otimes C_1 + 6\, C_2 \otimes C_2
```

identically over `Rational{BigInt}`, and $o$ is real symmetric with rational entries for rational
$g$ ($F = I$, single-site unit cell). No frame change or constant energy shift is needed.

## Candidate routes

1. **Free fermions / closed forms.** The 3-state Potts chain is genuinely interacting (central
   charge $c = 4/5$ at $g_c = 1$, non-Abelian $S_3$ symmetry) and has no free-fermion mapping or
   closed-form finite-ring partition function away from $g = 0, \infty$.
2. **Large-$g$ cluster expansion.** Perturbing around the polarized product state
   $|+\rangle^{\otimes L}$ at large $g$ could bound $\log Z_{2n} - 2\log Z_n$ uniformly in $n$,
   but requires a proved
   Kotecký–Preiss remainder bound tailored to the 3-state chain and would cover only very large
   $g$.
3. **Complete verified spectra at $n_0 = 4$ ($L = 4, 8$).** In the real physical basis, the model
   has on-site $\mathbb{Z}_2$ swap symmetry $S_{12} : |1\rangle \leftrightarrow |2\rangle$ and
   lattice reflection ($P = I$), which makes every momentum block real symmetric in the core
   `RingModel` / `VerifiedSpectra.ring_blocks` pipeline (no custom symmetry code required).
   - At $L = 4$: $3^4 = 81$ states, max block dim $\le 18$.
   - At $L = 8$: $3^8 = 6{,}561$ states, 10 real blocks, max dim $\le 430$ (sub-second dense
     eigensolve).
   - At $L = 10$ ($n_0 = 5$ is odd, though $X_\beta \succeq 0$ holds because the Trotter bond
     kernel $e^{\delta(3\delta_{a,b}-1)}$ is positive definite and on-site weights are positive;
     sticking to even $n_0$ avoids needing an extra odd-seed positivity proof and keeps direct
     compatibility with Lean's `RPRing`).
   - Cost: seconds per parameter point; covers large $g$ and provides an exact $L = 2, 4$ finite
     bridge for smaller $L_0$.
4. **Coupled half-length seeds at $n_0 = 6$ ($L = 6$ complete, $L = 12$ Ritz bounds; chosen as
   main route).** By the coupling identity and $P_{\mathrm{s}}(6, \beta) \le 1$,

   ```math
   \varepsilon_{\mathrm{s}} \ge 1 - \frac{Z_{12}(\beta_0)}{Z_6(\beta_0)^2}, \qquad
   \varepsilon_\tau \ge 1 - \frac{Z_{12}(2\beta_0)}{Z_6(\beta_0)^4} \ge 1 - P_\tau(12, \beta_0).
   ```

   Here $Z_6(\beta_0)$ comes from the complete verified 6-site spectrum ($3^6 = 729$ states, max
   block dim $\le 75$, instantaneous), and $Z_{12}$ is bounded below by rigorous Rayleigh–Ritz
   upper bounds (`CertifiedGaps.RitzBounds`) on the low levels of each of the 14 real symmetric
   blocks of the 12-site ring ($3^{12} = 531{,}441$ states, max block dim $\approx 22{,}300$).
   - **Scaling:** Building the 14 sparse interval-enclosed blocks and running Lanczos + `RitzBounds`
     at dimension $\approx 22{,}300$ fits in a few hundred MB of RAM and takes well under a minute
     per parameter point, allowing a thorough sweep down toward $g_c = 1$ and fast `--full`
     replays.
   - **Short-ring bridge:** Complete verified spectra at $L = 2$ and $L = 4$ (9 and 81 states) cost
     milliseconds and extend every $n_0 = 6$ bound down to every even $L \ge 2$ (where the finite
     gap exceeds the asymptotic bound) or $L \ge 4$.
   - **$n_0 = 8$ ($L = 16$):** $3^{16} = 43{,}046{,}721$ states ($\sim 1.35 \times 10^6$ per block),
     which exceeds the 3.5 GB worker memory budget for the core dictionary-based sparse builder.
   - **Clock-basis $\mathbb{Z}_3$ symmetry:** Transforming to the clock basis diagonalizes
     $\mathbb{Z}_3$ charge ($q \in \{0, 1, 2\}$, reducing block size by another factor of 3/2 with
     `flip`), but requires irrational $\omega = e^{2\pi i/3}$ entries not directly representable in
     `RingModel`'s `Complex{RationalBig}` format. Because the real-basis $L = 12$ blocks are
     already only $\sim 22{,}300$-dimensional, the real physical basis is simpler, exact over
     `Rational{BigInt}`, and directly usable in Lean 4.

## Outcome

Route 4 (coupled half-length seeds at $n_0 = 6$ with $L = 6$ complete verified spectra, $L = 12$
Rayleigh–Ritz upper bounds on 8 levels per block across all 14 real symmetric blocks, and
$L \in \{2, 4\}$ verified finite bridges) succeeded cleanly and rapidly (~22 s per parameter
point, peak RSS 1.42 GB). Six parameter points approaching $g_c = 1$ were certified for every
even ring length $L \ge 2$:

- $g = 4$: $(6, 1)$, $\Delta_L \ge 5.967840321$ (12-site gap $\approx 9.774$)
- $g = 3$: $(6, 39/32)$, $\Delta_L \ge 3.593756568$ (vs. $2.965082$ at complete $n_0 = 4$; 12-site
  gap $\approx 6.705$)
- $g = 5/2$: $(6, 11/8)$, $\Delta_L \ge 2.399475702$ (12-site gap $\approx 5.152$)
- $g = 2$: $(6, 27/16)$, $\Delta_L \ge 1.182177751$ (vs. $0.775306$ at complete $n_0 = 4$; 12-site
  gap $\approx 3.571$)
- $g = 7/4$: $(6, 2)$, $\Delta_L \ge 0.530554601$ (12-site gap $\approx 2.763$)
- $g = 13/8$: $(6, 75/32)$, $\Delta_L \ge 0.103518638$ (12-site gap $\approx 2.351$)

At $g = 8/5$ and $g = 3/2$, coupled $n_0 = 6$ seeds reach minimum coupled
$\varepsilon_\tau \approx 0.1758$ and $0.2623$, outside the admissible region; certifying closer
to $g_c = 1$ requires either an uncoupled upper bound on $Z_{12}(\beta)$, a larger seed length
($n_0 \ge 8$), or a cluster/transfer-operator bound.

