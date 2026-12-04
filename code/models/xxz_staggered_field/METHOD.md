# Spin-½ XXZ chain in a staggered field: method and diagnostics

## 1. Sublattice rotation and exact reflection positivity

On an even ring of $L$ spin-½ sites,

```math
H_L = \sum_{j=1}^L \bigl(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\bigr)
      - h \sum_{j=1}^L (-1)^j S_j^z.
```

With $J = iS^y$ (real antisymmetric), the physical bond is
$S^x \otimes S^x - J \otimes J + \Delta\, S^z \otimes S^z$. Conjugating every odd site by the
$\pi$ rotation $U = 2i S^y$ satisfies $U S^x U^\dagger = -S^x$, $U J U^\dagger = J$, and
$U S^z U^\dagger = -S^z$, mapping the Hamiltonian unitarily to the translation-invariant
rotated ring with

```math
h_{\mathrm{rot}} = -\bigl(S^x \otimes S^x + J \otimes J + \Delta\, S^z \otimes S^z\bigr),
\qquad o = -h S^z.
```

For every rational $\Delta > 0$, $-h_{\mathrm{rot}}$ has the exact 3-factor real RP
decomposition with factors $[S^x, J, S^z]$ and weights $[1, 1, \Delta]$, while $o$ is real
diagonal ($F = I$).

## 2. Two-site U(1) blocking

In the rotated frame, grouping adjacent sites $(a, b)$ into a two-spin cell conserves the U(1)
cell charge $q = S_a^z - S_b^z$ (`BLOCKING = (; cell = 2, charge = [0, 1, -1, 0], modulus = 0)`),
identical to minus the physical $S^z$ of the cell. The diagonal anisotropy $\Delta S^z \otimes S^z$
preserves this charge identically. At $L = 16$ ($8$ two-spin cells, $2^{16} = 65{,}536$ states),
charge and cell-momentum blocking reduces the largest Hermitian block to dimension $1{,}620$,
which `VerifiedSpectra.verified_eigen` encloses in ~100 s per parameter point and 1.45 GB peak
RSS.

## 3. Screening diagnostics across $(\Delta, h)$

From `scripts/scan.jl` ($n_0 = 8$, $\beta_0$ grid of $1/8$):

- **Easy-plane ($\Delta = 1/2$):** $(1/2, 1)$ certifies $\ge 0.8294$ and $(1/2, 1/2)$ certifies
  $\ge 0.3357$; $(1/2, 1/4)$ has no admissible $n_0 = 8$ seed because the correlation length grows
  faster toward the gapless Luttinger-liquid limit $h \to 0$.
- **Easy-axis ($\Delta = 2$ and $\Delta = 3$):** Because the $h = 0$ chain already has an
  easy-axis bulk gap with twofold Néel degeneracy, a small staggered field $h$ suffices to split
  the Néel doublet cleanly, certifying down to $h = 1/8$ at $n_0 = 8$ ($\Delta_L \ge 0.2773$ at
  $\Delta = 2, h = 1/8$; $\Delta_L \ge 0.5015$ at $\Delta = 3, h = 1/8$).
- **Finite-size Néel splitting:** At $(\Delta, h) = (3, 1/4)$, the $n_0 = 8$ asymptotic bound
  ($\approx 1.170$) exceeds the $L = 4$ finite-size gap ($\Delta_4 \approx 1.080$, limited by
  Néel-doublet splitting $\sim L h$), while $\Delta_6 \approx 1.368$ exceeds it. For all eight
  certified points in `src/points.jl`, both $\Delta_4$ and $\Delta_6$ exceed the certified bound,
  yielding uniform coverage for every even $L \ge 4$.
