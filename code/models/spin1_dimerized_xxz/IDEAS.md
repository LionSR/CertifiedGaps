# Route analysis: dimerized spin-1 XXZ chain

## Model

The periodic dimerized spin-1 XXZ chain of $L$ two-spin cells ($N = 2L$ spin-1 sites, local
cell dimension $d = 9$) is

```math
H_L(\Delta, \delta) = \sum_{j=1}^{L} \Big[
  (1 - \delta)\big(S_{2j-1}^x S_{2j}^x + S_{2j-1}^y S_{2j}^y + \Delta\, S_{2j-1}^z S_{2j}^z\big)
  + (1 + \delta)\big(S_{2j}^x S_{2j+1}^x + S_{2j}^y S_{2j+1}^y + \Delta\, S_{2j}^z S_{2j+1}^z\big)
\Big],
```

with anisotropy $\Delta \ge 0$ and dimerization $\delta \in (0, 1)$. This generalizes
`code/models/spin1_dimerized/` ($\Delta = 1$) across all three anisotropy regimes of the
uniform spin-1 XXZ chain ($\delta = 0$):

- $\Delta = 0$ (XY): gapless Luttinger liquid at $\delta = 0$; any $\delta > 0$ opens a
  dimerized gap.
- $\Delta = 1/2$ (easy-plane Haldane): gapped Haldane phase at $\delta = 0$, transitioning
  through a Gaussian critical point to the dimerized phase at larger $\delta$.
- $\Delta = 2, 3$ (easy-axis Néel): two-fold degenerate antiferromagnetic phase at $\delta = 0$,
  with a quantum phase transition at $\delta_c(\Delta) > 0$ into the unique-ground-state
  dimerized phase.

For every $\Delta \ge 0$ and $\delta \in (0, 1)$, grouping each weak pair $(2j-1, 2j)$ into a
two-spin cell $(a, b)$ puts the strong bond $(1 + \delta)$ between neighboring cells and the
weak bond $(1 - \delta)$ on-site. In the physical Cartesian spin-1 basis with real
antisymmetric generators $G_\alpha = i S^\alpha$ ($\alpha \in \{x, y, z\}$),
$-S_1^\alpha S_2^\alpha = G_\alpha \otimes G_\alpha$, so with internal cell swap $F = \mathrm{SWAP}$,

```math
-h_{\mathrm{bond}} = (1 + \delta)\big[(1 \otimes G_x) \otimes (G_x \otimes 1)
  + (1 \otimes G_y) \otimes (G_y \otimes 1)
  + \Delta (1 \otimes G_z) \otimes (G_z \otimes 1)\big]
  = \sum_\alpha C_\alpha \otimes F C_\alpha F,
```

and $o = -(1 - \delta)(G_x \otimes G_x + G_y \otimes G_y + \Delta\, G_z \otimes G_z)$ is real
symmetric and satisfies $F o F = o$. In the computational $S^z$ basis, rotating the second spin
of every cell by $V = \exp(-i\pi S^y)$ preserves exact rational entries and yields the exact
reflected RP factorization with `RingModel` charge $q = z_a - z_b$, spin-flip $P \otimes P$,
and reflection $\mathrm{SWAP} \cdot (P \otimes P)$.

## Candidate routes

### Route A: Complete verified spectra at even cell seed $n_0 = 2$ ($L = 2, 4$ cells; 4, 8 spins)

- **Mechanism:** Use the core `GapCertificates.certify_point` pipeline with complete verified
  spectra of the $L = 2$ ($9^2 = 81$) and $L = 4$ ($9^4 = 6{,}561$) cell rings, split by
  $U(1)$ charge $q$, spin-flip parity, translation momentum, and lattice reflection.
- **Scaling:** The largest symmetry block of $L = 4$ cells has dimension $\le 200$, so full
  verified diagonalization takes under 1 second per parameter point and well under 1 GB RAM.
- **Strengths:** Completely rigorous, fast `--full` replay, covers every even ring length
  $L \ge 2$ cells ($N \ge 4$ spins, $L = 2, 4, 6, \dots$ cells), and maps directly to
  `RPRing.seeded` in Lean 4 without needing an odd-seed transfer-positivity proof.
- **Limitation:** Because $n_0 = 2$ cells is only 4 spins, the spatial defect
  $1 - P_{\mathrm{s}}(2, \beta_0)$ grows once the correlation length exceeds $\sim 1$ cell,
  limiting the smallest reachable $\delta$ at each $\Delta$.

### Route B: Coupled half-length Ritz seeds at odd cell seed $n_0 = 3$ ($L = 3, 6$ cells; 6, 12 spins)

- **Mechanism:** Complete verified $L = 3$ cell spectrum ($9^3 = 729$) paired with sparse
  Rayleigh–Ritz lower bounds on $L = 6$ cells ($9^6 = 531{,}441$), using the transfer-operator
  positivity argument ($X_\beta = K K^* \succeq 0$) to permit odd $n_0 = 3$.
- **Scaling:** Significantly heavier than Route A (several seconds to tens of seconds per point
  for $3^{12}$ Krylov blocks), and requires proving `HasSpatialMomentBoundsAll` in Lean 4 for
  each $\Delta$.
- **Role:** Useful fallback if Route A fails to reach interesting dimerizations across
  $\Delta \in \{0, 1/2, 2, 3\}$.

### Route C: Perturbation around the isolated-dimer limit $\delta = 1$

- **Mechanism:** At $\delta = 1$, the ring decouples into $L$ independent strong dimers with
  exact singlet ground state $E_0(\Delta) = -(\Delta + \sqrt{\Delta^2 + 8})/2$ and dimer gap
  $2(\sqrt{\Delta^2 + 8} - \Delta)/2$ (for $\Delta \ge 1$) or $\frac{\Delta + \sqrt{\Delta^2 + 8}}{2} - 1$
  (for $\Delta \le 1$). Operator-norm perturbation bounds degrade rapidly as $1 - \delta$ grows.
- **Role:** Useful as an exact analytic sanity check for `test/runtests.jl`, not competitive
  with Route A for $\delta \le 9/10$.

## Chosen route

Start with **Route A** (complete verified $n_0 = 2$ cell seeds, covering every even $L \ge 2$
cells) across $\Delta \in \{0, 1/2, 2, 3\}$ and scan $\delta \in \{19/20, 9/10, 17/20, 4/5, 3/4, 7/10\}$
to map the certified region at $n_0 = 2$. If the $n_0 = 2$ grid already certifies a clean
multi-$\delta$ family across all four anisotropies, pair every certified point with a physical
Cartesian-basis Lean 4 `Record.Seeded` theorem in `Leaderboard.Records.SpinOneDimerizedXXZ`;
otherwise evaluate Route B at odd $n_0 = 3$ cells for smaller $\delta$.

## Outcome

**Route A succeeded** across all anisotropy regimes ($\Delta \in \{0, 1/2, 3/2, 2, 5/2, 3\}$)
flanking the isotropic point $\Delta = 1$ (`spin1_dimerized`), certifying 12 parameter points at
even cell seed $n_0 = 2$ (complete verified 2- and 4-cell spectra, covering **every even
$L \ge 2$ cells**, $N \ge 4$ spins), with certified lower bounds up to $\Delta_L \ge 0.728680$
at $(\Delta, \delta) = (3/2, 19/20)$. Every point is also paired with a physical Cartesian-basis
Lean 4 `Record.Seeded` theorem in `Leaderboard.Records.SpinOneDimerizedXXZ` using zero edits to
`code/lean/`.
