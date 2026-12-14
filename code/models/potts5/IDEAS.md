# 5-state quantum Potts chain (`potts5`): route analysis

## Model

The periodic 5-state quantum Potts chain on a ring of $L$ sites (local dimension $d = 5$):

```math
H_L = -\sum_{j=1}^L \sum_{m=1}^4 Z_j^m (Z_{j+1}^\dagger)^m
      - g \sum_{j=1}^L \sum_{m=1}^4 X_j^m,
```

where $Z = \mathrm{diag}(1, \omega, \omega^2, \omega^3, \omega^4)$ ($\omega = e^{2\pi i/5}$) and
$X |a\rangle = |a + 1 \bmod 5\rangle$. Equivalently, in the physical computational basis
$|0\rangle, \dots, |4\rangle$ with projectors $P_a = |a\rangle\langle a|$ and the all-ones matrix
$J_5 = \sum_{a,b} |a\rangle\langle b|$:

```math
H_L = -\sum_{j=1}^L \Bigl(5 \sum_{a=0}^4 P_{a,j} P_{a,j+1} - I\Bigr)
      - g \sum_{j=1}^L (J_{5,j} - I_5).
```

This matches the exact normalization of `potts3` ($q = 3$). While the $q = 2$ (Ising), $q = 3$
(`potts3`), and $q = 4$ (Ashkin–Teller $\lambda = 1$) quantum Potts chains all have continuous
second-order transitions at the Kramers–Wannier self-dual point $g_c = 1$, $q = 5$ is the first
$q$-state quantum Potts chain with a **first-order quantum phase transition** at $g_c = 1$
(Baxter 1973). For $g > 1$ the disordered paramagnetic phase has a unique gapped ground state.

## Reflection positivity

1. **Physical Potts basis ($F = I_5$, zero frame change, zero shift).** Setting the traceless
   diagonal projectors $Q_a = P_a - \frac{1}{5} I_5$ ($Q_a^\top = Q_a$, $\sum_{a=0}^4 Q_a = 0$),
   the bond interaction satisfies the exact rational identity
   ```math
   -h_{\mathrm{phys}} = 5 \sum_{a=0}^4 P_a \otimes P_a - I_5 \otimes I_5
                      = 5 \sum_{a=0}^4 Q_a \otimes Q_a
   ```
   with real symmetric on-site term $o_{\mathrm{phys}} = -g(J_5 - I_5)$ and trivial internal
   reflection $F = I_5$. This directly defines the Lean 4 `RPRing` in
   `Leaderboard.Models.Potts5` with zero frame change.
2. **$\mathbb{Z}_5$ Fourier (dual) basis for symmetry-reduced computation.** Conjugating every
   site by the exact unitary 5-point DFT $\mathcal{F}_{k,a} = \frac{1}{\sqrt{5}} \omega^{ka}$
   (verified algebraically in exact cyclotomic $\mathbb{Q}(\omega_5)$ arithmetic) diagonalizes
   the transverse field into $o_{\mathrm{dual}} = -g\,\mathrm{diag}(4, -1, -1, -1, -1)$ and maps
   the bond to the exact integer real symmetric matrix
   $-h_{\mathrm{dual}} = \sum_{m=1}^4 X^m \otimes (X^\dagger)^m = \sum_{m=1}^4 X^m \otimes (R X^m R)$,
   where $R |k\rangle = |-k \bmod 5\rangle$ is the charge-conjugation involution. Thus
   `dual_model(g)` is also directly reflection positive (reflected form with $F = R$) and commutes
   with $\mathbb{Z}_5$ charge (`charge = [0, 1, 2, 3, 4]`, `modulus = 5`), charge conjugation
   `flip = R`, translations, and trivial lattice reflection `reflection = I_5`.

## Candidate routes

1. **Coupled half-length Ritz seeds at $n_0 = 4$ ($L = 4$ complete, $L = 8$ sparse Ritz) in the
   $\mathbb{Z}_5$ Fourier basis (chosen).**
   - *Symmetry reduction:* At $L = 4$ ($5^4 = 625$ states), complete `verified_eigen` takes
     $< 0.05$ s. At $L = 8$ ($5^8 = 390{,}625$ states), $\mathbb{Z}_5$ charge, `flip = R`,
     translations, and trivial lattice reflection decompose $H_8$ into only 20 real symmetric
     blocks (10 blocks in $q = 0$ with $p = \pm 1$, max dim $\le 4{,}950$; 10 blocks in
     $q \in \{1, 2\}$ with multiplicity 2, max dim $\le 9{,}800$).
   - *Scaling:* Rigorous sparse Rayleigh–Ritz upper bounds (`RitzBounds.partial_ring_spectrum`,
     12 levels per block) across all 20 real blocks at $L = 8$ run in ~15–25 s per parameter point
     and $< 1.5$ GB RAM, with zero trust in Lanczos (every Ritz value is rigorously bounded above
     under the IEEE binary64 model). The exact coupling identity turns these lower bounds on
     $\log Z_8(\beta_0)$ and $\log Z_8(2\beta_0)$ plus the complete verified $L = 4$ spectrum into
     rigorous seed defects $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$ for every even $L \ge 4$,
     directly feeding 14-step physical-basis Lean 4 `Record.Seeded` theorems.
2. **Complete dense spectra at $n_0 = 4$ ($L = 4, 8$).**
   - *Why not primary:* Dense `verified_eigen` on ten 9,800-dimensional blocks at $L = 8$ would
     require ~30+ minutes and $> 3$ GB RAM per point, exceeding our memory budget, while coupled
     $n_0 = 4$ Ritz achieves near-identical bounds in seconds.
3. **Complete spectra at $n_0 = 2$ ($L = 2, 4$).**
   - *Why not primary:* At $n_0 = 2$ sites, finite-size effects are large and only very large
     $g \gtrsim 4$ is admissible, whereas coupled $n_0 = 4$ reaches much closer to the first-order
     transition $g_c = 1$.

## Outcome

Route 1 succeeded cleanly, yielding 6 coupled half-length $n_0 = 4$ Ritz certificates across
$g \in \{4, 7/2, 3, 5/2, 9/4, 2\}$ (complete verified 4-site spectrum with max eigenvalue radius
$2.60 \times 10^{-11}$, plus rigorous 8-site Rayleigh–Ritz upper bounds on the lowest 12 levels of
all 20 real symmetry blocks, padded by $10^{-8}$), covering **every even $L \ge 4$ sites**:

- $g = 4$: $\Delta_L \ge 7.871083$ (Lean $> 7.870971$)
- $g = 7/2$: $\Delta_L \ge 6.166988$ (Lean $> 6.166889$)
- $g = 3$: $\Delta_L \ge 4.480075$ (Lean $> 4.479985$)
- $g = 5/2$: $\Delta_L \ge 2.750316$ (Lean $> 2.750238$)
- $g = 9/4$: $\Delta_L \ge 1.840819$ (Lean $> 1.840747$)
- $g = 2$: $\Delta_L \ge 0.834492$ (Lean $> 0.834430$)

At $g = 15/8$ and below, coupled $n_0 = 4$ is inadmissible; reaching closer to the first-order
transition at $g_c = 1$ requires an uncoupled upper bound on $Z_8$ or a larger seed length.
Every certified point has a companion physical-basis Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.Potts5` backed by `Leaderboard.Models.Potts5` (proving `oc_eq` and
`bondMatrix_eq` with zero edits to `code/lean/`).
