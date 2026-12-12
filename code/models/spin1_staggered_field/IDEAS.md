# Spin-1 Heisenberg chain in a staggered field: route analysis

We want to certify uniform spectral gaps for the periodic spin-1 Heisenberg antiferromagnetic
chain in a staggered magnetic field,

```math
H_L = \sum_{j=1}^L \mathbf{S}_j \cdot \mathbf{S}_{j+1} - h \sum_{j=1}^L (-1)^j S_j^z,
\qquad \mathbf{S}_j^2 = 2I, \quad h > 0,
```

with one spin-1 site per unit cell ($d = 3$).

## Why this model

This is the spin-1 counterpart of `code/models/heisenberg_staggered_field/`. Unlike the spin-1/2
chain (which is gapless at $h = 0$), the spin-1 chain sits in the gapped Haldane phase at $h = 0$
($\Delta \approx 0.4105$). Because the staggered field explicitly breaks the symmetries protecting
the Haldane SPT phase, the spectral gap never closes along the entire ray $h \in [0, \infty)$
(Tsukano and Nomura, 1998), increasing smoothly from the Haldane gap at $h = 0$ to the
large-$h$ Néel limit $\Delta(h) \approx h + 2$.

## Exact reflection positivity via sublattice rotation

In the $S^z$ basis $(|{+1}\rangle, |0\rangle, |{-1}\rangle)$ using the integer matrices of
`CertifiedGaps.Spins.integer_spin_one` ($x = \sqrt{2} S^x$, $a = \sqrt{2} i S^y$ real
antisymmetric, and $S^z = \mathrm{diag}(1, 0, -1)$), the physical bond is
$h_{\mathrm{phys}} = S^z \otimes S^z + \frac{1}{2} x \otimes x - \frac{1}{2} a \otimes a$.
Conjugating every odd site by the exact real symmetric involution
$R_1 = e^{i\pi S^y} = \mathrm{antidiag}(1, -1, 1)$ satisfies $R_1 S^z R_1 = -S^z$,
$R_1 x R_1 = -x$, and $R_1 a R_1 = a$. On every even ring, this unitary transformation maps the
staggered field to a uniform real symmetric on-site term $o_{\mathrm{rot}} = -h S^z$ and maps
every bond to

```math
-h_{\mathrm{rot}} = \tfrac{1}{2}\, x \otimes x + \tfrac{1}{2}\, a \otimes a + S^z \otimes S^z,
```

which is exact real reflection positive with one-site unit cell ($d = 3$) and no internal
reflection ($F = I$). In Lean 4, `Leaderboard.Models.SpinOneStaggeredField` can formalize both
the rotated `RPRing` and the physical staggered-field spectrum (`physicalSpectrum`) by alternating
$R_1$ conjugation on odd sites, following `CertifiedGaps.Models.StaggeredHeisenbergPhysical`.

## Symmetries and scaling

In the one-site rotated frame, $x \otimes x$ and $a \otimes a$ change $S_1^z$ and $S_2^z$ each
by $\pm 1$, so:

- On one-site cells ($d = 3$), the model conserves `charge = [1, 0, 1]`, `modulus = 2` (parity of
  $|S^z|$) and lattice reflection `reflection = I` (every momentum block is real symmetric).
- On two-site cells ($d = 9$, `cell = 2`), the model conserves the full physical $U(1)$ charge
  $q = S_a^z - S_b^z \in \{-2, -1, 0, 1, 2\}$ (`modulus = 0`).

| Ring length $L$ | Hilbert space $3^L$ | 2-site $U(1)$ max block | 1-site real max block | Cost |
|---:|---:|---:|---:|---|
| 4 | 81 | $\le 12$ | $\le 15$ | $< 0.05$ s |
| 6 | 729 | $\le 55$ | $\le 70$ | $< 0.1$ s |
| 8 | 6,561 | $\le 285$ | $\le 430$ | $< 0.5$ s |
| 12 | 531,441 | $\le 12,350$ (complex) | $\le 22,160$ (real) | dense heavy; real Ritz $\sim 20$ s |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 4$ ($L = 4, 8$)
With 2-site $U(1)$ blocking (`BLOCKING`), all blocks at $L = 8$ have dimension at most $285$, so
`certify_point` completes in $< 2$ seconds per parameter point. Directly covers every even
$L \ge 4$ sites and pairs cleanly with `Leaderboard.RPRing.seeded` at $L_0 = n_0 = 4$. Works well
at moderate to large $h$ ($h \gtrsim 1.5$–$2$), where the correlation length is short.

### Route 2: Coupled half-length Ritz seeds at $n_0 = 6$ ($L = 6$ complete + $L = 12$ sparse Ritz)
Uses the complete verified 6-site spectrum ($3^6 = 729$, $< 0.1$ s) together with core
`RitzBounds.partial_ring_spectrum` on the 14 real symmetric blocks of the 1-site rotated model at
$L = 12$ (max dim $\approx 22,160$, $< 1.5$ GB RAM, $\sim 20$–$40$ s per point). Covers every even
$L \ge 6$ sites directly (and matches `Leaderboard.RPRing.seeded` at $L_0 = n_0 = 6$ with no
bridge needed, or $L_0 = 4$ if bridged), pushing certification to substantially smaller staggered
fields $h$ closer to the Haldane limit $h = 0$.

### Route 3: Complete verified spectra at $n_0 = 6$ ($L = 6, 12$)
Dense verified eigendecomposition of blocks up to dimension $12,350$ (complex) or $22,160$ (real)
exceeds the 3.5 GB worker memory cap ($\sim 2.4$–$3.9$ GB for one dense matrix alone). Not viable
within the host memory budget.

## Chosen route

Screen $h \in [1/4, 4]$ with floating-point spectra at $n_0 = 4$ (complete $L = 4, 8$) and
$n_0 = 6$ (coupled Ritz $L = 6, 12$). Use **Route 2** (coupled $n_0 = 6$ Ritz seeds) where it
extends to smaller $h$ or substantially sharpens the bound, and compare against **Route 1**
($n_0 = 4$ complete spectra) so we pick the cleanest, tightest set of points covering a broad
range of $h$ down toward the Haldane regime, with full Lean 4 formalization in the physical
staggered-field frame (`Leaderboard.Models.SpinOneStaggeredField`,
`Leaderboard.Chains.SpinOneStaggeredField`, `Leaderboard.Records.SpinOneStaggeredField`).

## Outcome

**Succeeded via Route 2 (coupled $n_0 = 6$ Ritz seeds) + physical-frame Lean 4 formalization.**
Route 1 ($n_0 = 4$ complete spectra at $L = 4, 8$) certified $h \in \{4, 3, 2, 3/2, 1\}$
($\Delta_L \ge 2.802, 2.031, 1.228, 0.787, 0.238$), failing at $h = 3/4$. Route 2 (complete 6-site
spectrum plus 14 real symmetry blocks of $L = 12$ via `RitzBounds`, max dim $22{,}156$, 8 levels in
charge 0 and 4 in charge 1, $10^{-8}$ defect padding) improved every bound by $19\text{–}161\%$ and
extended certification down to $h = 3/4$ and $h = 7/10$:

- $h = 4$: $(6, 7/4)$, $\Delta_L \ge 3.331408$ (Lean $> 3.331376$);
- $h = 3$: $(6, 15/8)$, $\Delta_L \ge 2.499779$ (Lean $> 2.499749$);
- $h = 2$: $(6, 17/8)$, $\Delta_L \ge 1.622601$ (Lean $> 1.622575$);
- $h = 3/2$: $(6, 9/4)$, $\Delta_L \ge 1.152767$ (Lean $> 1.152742$);
- $h = 1$: $(6, 5/2)$, $\Delta_L \ge 0.619806$ (Lean $> 0.619784$);
- $h = 3/4$: $(6, 11/4)$, $\Delta_L \ge 0.285022$ (Lean $> 0.285001$);
- $h = 7/10$: $(6, 23/8)$, $\Delta_L \ge 0.198654$ (Lean $> 0.198635$).

All 7 certificates generated in 2 m 16 s (1.35 GB peak RSS), passed `check.jl` (34.3 s),
`check.jl --full` (2 m 06 s, 1.48 GB peak RSS), `test/runtests.jl` (38/38, 46.3 s), and full
Lean 4 formalization (`Leaderboard.Models.SpinOneStaggeredField` proving `physicalSpectrum_eq`,
`Leaderboard.Chains.SpinOneStaggeredField`, `Leaderboard.Records.SpinOneStaggeredField`, audited
with standard axioms only and replayed in `leanchecker`). At $h \le 5/8$, coupled $n_0 = 6$ seeds
are no longer admissible.
