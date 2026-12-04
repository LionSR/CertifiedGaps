# Spin-½ XXZ chain in a staggered field: route analysis

## Model and reflection positivity

The spin-½ XXZ chain in a staggered longitudinal field on a periodic ring of even length $L$
($d = 2$, lengths $L$ count sites) is

```math
H_L = \sum_{j=1}^L \bigl(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\bigr)
      - h \sum_{j=1}^L (-1)^j S_j^z,
```

with anisotropy $\Delta > 0$ and staggered field $h > 0$. The isotropic point $\Delta = 1$ is
already certified in `code/models/heisenberg_staggered_field/`; this family explores both the
easy-plane regime ($0 < \Delta < 1$, where the $h = 0$ chain is gapless Luttinger liquid and
$h > 0$ opens a gap) and the easy-axis regime ($\Delta > 1$, where the $h = 0$ chain has a
twofold-degenerate Néel ground state and any $h > 0$ selects a unique gapped Néel ground state).

**Sublattice rotation and exact reflection positivity.** Applying the $\pi$ rotation
$U = e^{i\pi S^y} = 2 i S^y$ to every odd site on an even ring reverses $S^x$ and $S^z$ while
fixing $J = i S^y$ (real antisymmetric). This maps the staggered field to a uniform field
$o = -h S^z$ and the bond to

```math
h_{\mathrm{rot}} = -\bigl(S^x \otimes S^x + J \otimes J + \Delta\, S^z \otimes S^z\bigr).
```

Thus for every rational $\Delta > 0$, exact reflection positivity holds over `Rational{BigInt}`
with real factors $C_1 = S^x$, $C_2 = J = iS^y$, $C_3 = S^z$, positive rational weights
$`w = [1, 1, \Delta]`$, real diagonal $o = -h S^z$, and $F = I$ (single-site unit cell in the
rotated frame).

## Candidate routes

1. **Free fermions / closed forms.** For $\Delta \ne 0$, the $S_j^z S_{j+1}^z$ interaction is
   quartic in Jordan–Wigner fermions and the staggered field breaks Bethe-ansatz integrability,
   so no closed-form finite-ring partition function exists.
2. **Complete verified spectra at $n_0 = 8$ ($L = 8, 16$) with two-site U(1) blocking (chosen
   route).** Just as in `heisenberg_staggered_field`, the rotated bond flips both spins of a
   pair together or neither, so grouping sites into two-spin cells $(a, b)$ conserves the U(1)
   cell charge $q = S_a^z - S_b^z \in \{0, 1, -1, 0\}$ (`BLOCKING = (; cell = 2, charge = [0, 1,
   -1, 0], modulus = 0)`), which equals minus the physical $S^z$ of the cell because the
   anisotropy term $\Delta S_j^z S_{j+1}^z$ is diagonal in $S^z$.
   - At $L = 16$ ($2^{16} = 65{,}536$ states), splitting into U(1) charge and 8-cell momentum
     gives blocks of dimension at most $1{,}620$ (complex Hermitian, enclosed via `verified_eigen`
     using four real GEMMs per product).
   - Cost: ~30–60 s and < 1 GB RAM per parameter point for complete verified spectra at $n_0 = 8$
     ($L = 8, 16$), with direct uncoupled $P_{\mathrm{s}}(8, \beta_0)$ and $P_\tau(16, \beta_0)$
     and no `partial_*.json` files.
   - **Short-ring bridge:** Complete verified spectra at $L \in \{2, 4, 6\}$ (4, 16, 64 states)
     cost milliseconds and extend bounds down to every even $L \ge 2$ (or $L \ge 4$ / $L \ge 6$
     depending on the finite-size gap of the easy-axis Néel doublet at small $h$, which splits as
     $\Delta_{\text{Néel}}(L) \sim L h$).
3. **Coupled half-length seeds at $n_0 = 12$ ($L = 12$ complete, $L = 24$ Ritz bounds).** The
   24-site ring in $|q| \le 1$ has complex Hermitian momentum blocks of dimension up to
   $\approx 2.25 \times 10^5$, which requires complex Hermitian `RitzBounds` (not in `upstream/main`
   core) and ~5 min / 2.7 GB per point. Route 2 uses only the unmodified `upstream/main` core
   and certifies a broad 2D $(\Delta, h)$ grid across both $\Delta < 1$ and $\Delta > 1$ in a
   few minutes.

## Outcome

Route 2 (complete verified spectra at $n_0 = 8$ with two-site U(1) blocking and $L \in \{4, 6\}$
verified finite bridges) succeeded cleanly in 14 min 02 s total (peak RSS 1.45 GB). Eight points
spanning both easy-plane ($\Delta = 1/2$) and easy-axis ($\Delta = 2, 3$) regimes were certified
for every even ring length $L \ge 4$:

- **$\Delta = 1/2$ (easy-plane):** $h = 1$ ($\ge 0.829353$), $h = 1/2$ ($\ge 0.335712$);
  $h = 1/4$ has no admissible $n_0 = 8$ seed.
- **$\Delta = 2$ (easy-axis):** $h = 1$ ($\ge 1.841633$), $h = 1/2$ ($\ge 1.200001$),
  $h = 1/4$ ($\ge 0.706359$), $h = 1/8$ ($\ge 0.277289$).
- **$\Delta = 3$ (strong easy-axis):** $h = 1/2$ ($\ge 1.871078$), $h = 1/8$ ($\ge 0.501452$).

