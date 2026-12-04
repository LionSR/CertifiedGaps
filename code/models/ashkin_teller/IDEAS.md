# Quantum Ashkin–Teller chain: route analysis

## Model and reflection positivity

The quantum Ashkin–Teller chain on a periodic ring of $L$ two-qubit sites ($d = 4$, two spin-1/2
degrees of freedom $a, b$ per site) is

```math
H_L = -\sum_{j=1}^L \bigl(Z_{j,a} Z_{j+1,a} + Z_{j,b} Z_{j+1,b}
      + \lambda\, Z_{j,a} Z_{j,b} Z_{j+1,a} Z_{j+1,b}\bigr)
      - g \sum_{j=1}^L \bigl(X_{j,a} + X_{j,b} + \lambda\, X_{j,a} X_{j,b}\bigr),
```

with $\lambda \ge 0$ and transverse field $g > 0$.

- For every $0 \le \lambda \le 1$, the chain is Kramers–Wannier self-dual with a continuous
  critical line at $g_c(\lambda) = 1$ (central charge $c = 1$ with continuously varying critical
  exponents).
- At $\lambda = 0$, the chain decouples into two independent transverse-field Ising chains.
- At $\lambda = 1$, it is the **4-state quantum Potts chain** ($S_4$ permutation symmetry),
  since $Z_a Z_{a'} + Z_b Z_{b'} + Z_a Z_b Z_{a'} Z_{b'} = 4\delta_{\sigma,\sigma'} - 1$ and
  $X_a + X_b + X_a X_b = 4 P_+ - I$.
- For $g > 1$ and $0 \le \lambda \le 1$ (paramagnetic phase), the model has a unique ground state
  and a positive uniform spectral gap $\Delta(\lambda, g) > 0$.

**Hadamard frame and exact reflection positivity.** Applying the exact rational orthogonal
involution $W = (H \otimes H)/2$ (with $`H = \begin{pmatrix}1 & 1\\ 1 & -1\end{pmatrix}`$) to
every site swaps $X \leftrightarrow Z$ on both qubits, giving

```math
h = -(X_a X_{a'} + X_b X_{b'} + \lambda\, X_a X_b X_{a'} X_{b'}), \qquad
o = -g\,(Z_a + Z_b + \lambda\, Z_a Z_b).
```

For every rational $\lambda > 0$, the three real integer matrices $C_1 = X \otimes I$,
$C_2 = I \otimes X$, and $C_3 = X \otimes X$ with positive rational weights
$`w = [1, 1, \lambda]`$ satisfy

```math
-h = C_1 \otimes C_1 + C_2 \otimes C_2 + \lambda\, C_3 \otimes C_3
```

identically over `Rational{BigInt}`, and $o$ is real diagonal ($F = I$, single-site cell). In
the physical frame the same identity holds with $Z \otimes I$, $I \otimes Z$, $Z \otimes Z$.

## Candidate routes

1. **Free fermions / closed forms.** For $\lambda > 0$, the four-spin coupling
   $Z_a Z_b Z_{a'} Z_{b'}$ and on-site $X_a X_b$ are four-fermion interactions under
   Jordan–Wigner, so no free-fermion closed form exists away from $\lambda = 0$.
2. **Large-$g$ cluster expansion.** Perturbing around $|+\rangle^{\otimes 2L}$ could bound
   $\log Z_{2n} - 2\log Z_n$ for arbitrary $n$, but requires a custom proved Kotecký–Preiss
   remainder bound and would cover only very large $g$.
3. **Complete verified spectra at $n_0 = 4$ ($L = 4, 8$; chosen route).** In the Hadamard-rotated
   frame, the chain conserves both qubit parities $P_a = \prod_j Z_{j,a}$ (`charge = [0, 1, 0, 1]`,
   `modulus = 2`) and $P_b = \prod_j Z_{j,b}$ (`symmetries = [diag(1, 1, -1, -1)]`), together with
   lattice reflection (`reflection = I`), splitting every ring into exact real symmetric blocks in
   the shared core `RingModel` / `VerifiedSpectra` pipeline:
   - $L = 2$: $4^2 = 16$ states (instantaneous; serves as verified `finite_bridge` extending every
     certified bound down to every even $L \ge 2$).
   - $L = 4$: $4^4 = 256$ states, 12 real blocks, max dim $\le 24$ (instantaneous).
   - $L = 8$: $4^8 = 65{,}536$ states, 20 real blocks, max dim $\approx 2{,}100$ (complete dense
     verified spectrum in ~1–2 min and < 1.5 GB RAM, with direct uncoupled
     $P_{\mathrm{s}}(4, \beta)$ and $P_\tau(8, \beta)$ — no coupling penalty and no
     `partial_*.json` files).
   - Furthermore, the bare paramagnetic excitation gap scales as $2g(1 + \lambda)$ (at
     $\lambda = 1$, $4g$), so larger $\lambda$ strengthens the gap at fixed $g > 1$ and makes
     complete $n_0 = 4$ seeds effective well below $g = 3$.
4. **Coupled half-length seeds at $n_0 = 6$ ($L = 6$ complete, $L = 12$ Ritz bounds).** The 12-site
   ring has $4^{12} = 16{,}777{,}216$ states ($\approx 3.5 \times 10^5$ per $\mathbb{Z}_2 \times
   \mathbb{Z}_2 \times$ momentum block). Experience on `two_leg_tfim` (same local dimension
   $d = 4$ and symmetry order 4) shows the core dictionary-based sparse block builder peaks around
   4.2 GB RAM and ~38 min per parameter point, exceeding our 3.5 GB worker memory cap. Thus route 3
   (complete $n_0 = 4$) is chosen here; route 4 remains a clear follow-up on a machine with
   $\ge 6$ GB RAM.

## Outcome

Route 3 (complete verified spectra at $n_0 = 4$ in the Hadamard-rotated frame with
$P_a \times P_b \times$ momentum blocking and $L = 2$ verified finite bridges) succeeded cleanly
within 1.25 GB peak RSS (~100–120 s per parameter point). Ten points on the $(\lambda, g)$ grid
above the self-dual critical line $g_c(\lambda) = 1$ were certified for every even ring length
$L \ge 2$:

- **$\lambda = 1$ (4-state quantum Potts chain):**
  $g = 3$ ($\ge 4.259981$), $g = 5/2$ ($\ge 2.836848$), $g = 2$ ($\ge 1.357142$),
  $g = 7/4$ ($\ge 0.536318$); $g = 3/2$ has no admissible $n_0 = 4$ seed.
- **$\lambda = 1/2$:**
  $g = 3$ ($\ge 2.974781$), $g = 5/2$ ($\ge 1.896800$), $g = 2$ ($\ge 0.772742$);
  $g = 7/4$ has no admissible $n_0 = 4$ seed.
- **$\lambda = 1/4$:**
  $g = 3$ ($\ge 2.123547$), $g = 5/2$ ($\ge 1.248983$), $g = 2$ ($\ge 0.294335$).

