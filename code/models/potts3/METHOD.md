# 3-state quantum Potts chain: method and diagnostics

## 1. Hamiltonian and exact reflection positivity

On a periodic ring of $L$ three-level sites ($d = 3$),

```math
H_L = -\sum_{j=1}^L \bigl(Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1}\bigr)
      - g \sum_{j=1}^L \bigl(X_j + X_j^\dagger\bigr),
```

with $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i/3}$) and cyclic shift
$X|a\rangle = |a + 1 \bmod 3\rangle$. In the computational basis
$`\{|0\rangle, |1\rangle, |2\rangle\}`$,

```math
(Z \otimes Z^\dagger + Z^\dagger \otimes Z)_{ab, ab} =
\begin{cases}
  2 & a = b, \\
  \omega + \omega^2 = -1 & a \ne b,
\end{cases}
```

so the bond matrix $h$ is real diagonal with entries $-2$ (same state) and $+1$ (distinct
states), and $o = -g(X + X^\dagger)$ has zeros on the diagonal and $-g$ off the diagonal.

Define the real diagonal rational matrices $C_1 = \mathrm{diag}(1, -1/2, -1/2)$ and
$C_2 = \mathrm{diag}(0, 1/2, -1/2)$. Then $2 C_1 \otimes C_1 + 6 C_2 \otimes C_2$ is diagonal
with entries:
- $(0,0)$: $2 \cdot 1^2 + 0 = 2$;
- $(0,1), (0,2), (1,0), (2,0)$: $2 \cdot 1 \cdot (-1/2) + 0 = -1$;
- $(1,1), (2,2)$: $2 \cdot (-1/2)^2 + 6 \cdot (\pm 1/2)^2 = 1/2 + 3/2 = 2$;
- $(1,2), (2,1)$: $2 \cdot (-1/2)^2 + 6 \cdot (1/2)(-1/2) = 1/2 - 3/2 = -1$.

Hence $-h = 2 C_1 \otimes C_1 + 6 C_2 \otimes C_2$ holds identically over `Rational{BigInt}` with
zero constant shift and no local frame change.

## 2. Symmetry blocking and cost

`Potts3.potts3(g)` declares the on-site swap $S_{12}$ ($|1\rangle \leftrightarrow |2\rangle$) as
a $\mathbb{Z}_2$ symmetry and `reflection = I` as the lattice reflection ($j \mapsto -j$).
`VerifiedSpectra.ring_blocks` splits the $3^L$-dimensional Hilbert space into exact $S_{12}$
parity $\times$ momentum blocks ($\pm k$ merged with multiplicity 2, all real symmetric):

| $L$ | total dim $3^L$ | blocks | max block dim | role |
|---:|---:|---:|---:|---|
| 2 | 9 | 4 | 4 | finite bridge |
| 4 | 81 | 6 | 18 | finite bridge |
| 6 | 729 | 8 | 75 | complete $Z_6(\beta_0)$ |
| 8 | 6,561 | 10 | 430 | screening / unit tests |
| 12 | 531,441 | 14 | 22,218 | coupled Ritz lower bound on $Z_{12}$ |

For each of the 14 blocks of the 12-site ring, `RitzBounds.partial_ring_spectrum` constructs the
sparse interval-enclosed block matrix, computes 8 Lanczos Ritz vectors (`tol = 1e-8`,
`krylovdim = 36`), and certifies rigorous upper bounds on the lowest 8 eigenvalues of that block
in ~0.4 s per block (~22 s per parameter point total).

## 3. Screening diagnostics

### Complete spectra at $n_0 = 4$ ($L = 4, 8$)

From `scripts/scan.jl` ($\beta_0$ grid of $1/16$):

| $g$ | $\Delta(L=2)$ | $\Delta(L=4)$ | $\Delta(L=8)$ | best $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | $n_0 = 4$ bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6.8006 | 6.6851 | 6.7051 | 15/16 | 0.01875 | 0.01634 | 2.965082 |
| 2 | 3.8456 | 3.5409 | 3.5681 | 11/8 | 0.10527 | 0.04572 | 0.775306 |
| 3/2 | 2.4416 | 1.9493 | 1.9187 | — | — | — | no seed |

### Coupled seeds at $n_0 = 6$ ($L = 6$ complete, $L = 12$ Ritz)

Scanning on a $\beta_0$ grid of $1/32$ shows that coupled $n_0 = 6$ certifies down to
$g = 13/8 = 1.625$ and fails at $g = 8/5 = 1.6$:

- At $g = 8/5$: minimum coupled $\varepsilon_\tau \approx 0.1758$ (with
  $\varepsilon_{\mathrm{s}} \approx 0.0826$ at $\beta = 5/2$), outside the admissible region.
- At $g = 3/2$: minimum coupled $\varepsilon_\tau \approx 0.2623$ (with
  $\varepsilon_{\mathrm{s}} \approx 0.1266$ at $\beta = 85/32$).
- Comparing 6, 8, and 10 Ritz levels per block at $g = 2$ and $g = 13/8$ showed agreement to
  $< 10^{-8}$ in both defects; certificates use 8 levels per block.

## 4. Verification summary

All six certificates (`g ∈ {4, 3, 5/2, 2, 7/4, 13/8}`) were generated with `certify.jl` (3 min 00 s,
peak RSS 1.42 GB) and verified with:

- `check.jl` (fast): PASS, 28.0 s;
- `check.jl --full` (fresh 12-site Ritz bounds from scratch): PASS, 2 min 48 s, peak RSS 1.43 GB;
- `test/runtests.jl`: 4,167/4,167 assertions passed in 38.2 s.
