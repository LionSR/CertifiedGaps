# Quantum Ashkin–Teller chain: method and diagnostics

## 1. Model, Hadamard frame, and exact reflection positivity

On a periodic ring of $L$ two-qubit sites ($d = 4$, two spin-1/2 degrees of freedom $a, b$ per
site),

```math
H_L = -\sum_{j=1}^L \bigl(Z_{j,a} Z_{j+1,a} + Z_{j,b} Z_{j+1,b}
      + \lambda\, Z_{j,a} Z_{j,b} Z_{j+1,a} Z_{j+1,b}\bigr)
      - g \sum_{j=1}^L \bigl(X_{j,a} + X_{j,b} + \lambda\, X_{j,a} X_{j,b}\bigr).
```

At $\lambda = 1$, label the four basis states of site $j$ by
$`\sigma_j = (s_{j,a}, s_{j,b}) \in \{0,1\}^2`$. Since
$Z_{j,a} Z_{j+1,a} + Z_{j,b} Z_{j+1,b} + Z_{j,a} Z_{j,b} Z_{j+1,a} Z_{j+1,b}$ equals $3$
when $\sigma_j = \sigma_{j+1}$ and $-1$ otherwise, the bond is
$-(4\delta_{\sigma_j, \sigma_{j+1}} - 1)$ and the on-site term is $-g(4 P_{+,j} - I)$:
the **4-state quantum Potts chain**.

Conjugating every site by the exact rational orthogonal involution $W = (H \otimes H)/2$
($`H = \begin{pmatrix}1 & 1\\ 1 & -1\end{pmatrix}`$) exchanges $X \leftrightarrow Z$ on both
qubits, yielding

```math
h = -(X_a X_{a'} + X_b X_{b'} + \lambda\, X_a X_b X_{a'} X_{b'}), \qquad
o = -g(Z_a + Z_b + \lambda\, Z_a Z_b).
```

For every rational $\lambda > 0$, the exact rational identity

```math
-h = (X \otimes I) \otimes (X \otimes I) + (I \otimes X) \otimes (I \otimes X)
     + \lambda\, (X \otimes X) \otimes (X \otimes X)
```

establishes reflection positivity with $F = I$ and real diagonal $o$.

## 2. Symmetry blocking and cost

In the rotated frame, `AshkinTeller.ashkin_teller(λ, g)` declares $P_a = \prod_j Z_{j,a}$ as a
$\mathbb{Z}_2$ charge (`charge = [0, 0, 1, 1]`, `modulus = 2`), $P_b = \prod_j Z_{j,b}$ as an
exact commuting $\mathbb{Z}_2$ symmetry (`symmetries = [PARITY_B]`), and lattice reflection
(`reflection = I`). `VerifiedSpectra.ring_blocks` splits the $4^L$-dimensional space into exact
real symmetric blocks:

| $L$ | total dim $4^L$ | blocks | max block dim | role |
|---:|---:|---:|---:|---|
| 2 | 16 | 8 | 4 | finite bridge |
| 4 | 256 | 12 | 24 | complete $Z_4(\beta_0)$ |
| 8 | 65,536 | 20 | 2,088 | complete $Z_8(\beta_0), Z_8(2\beta_0)$ |

At $L = 8$, the complete verified spectrum (`verified_eigen` on all 20 real symmetric blocks)
takes ~100 s per parameter point and peaks at 1.25 GB RSS, with largest eigenvalue enclosure
radius $\approx 3.2 \times 10^{-8}$.

## 3. Screening diagnostics

From `scripts/scan.jl` ($\beta_0$ grid of $1/32$):

- **$\lambda = 1$ (4-state quantum Potts):** $g \in \{3, 5/2, 2, 7/4\}$ certify cleanly at
  $n_0 = 4$ (with $\Delta_L \ge 4.260, 2.837, 1.357, 0.536$); $g = 3/2$ has no admissible
  $n_0 = 4$ seed.
- **$\lambda = 1/2$:** $g \in \{3, 5/2, 2\}$ certify cleanly ($\Delta_L \ge 2.975, 1.897, 0.773$);
  $g = 7/4$ has no admissible $n_0 = 4$ seed.
- **$\lambda = 1/4$:** $g \in \{3, 5/2, 2\}$ certify cleanly ($\Delta_L \ge 2.124, 1.249, 0.294$).

At fixed $g > 1$, increasing $\lambda$ widens the bare paramagnetic gap $2g(1 + \lambda)$,
allowing $n_0 = 4$ to reach closer to the self-dual critical line $g_c = 1$ at $\lambda = 1$ than
at smaller $\lambda$. Extending closer to $g_c = 1$ via coupled $n_0 = 6$ ($L = 12$, $4^{12}$
states, blocks $\approx 3.5 \times 10^5$) is straightforward with core `RitzBounds` on a host
with $\ge 6$ GB RAM.
