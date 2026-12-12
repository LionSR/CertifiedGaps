# Spin-1 XXZ chain with single-ion anisotropy: route analysis

We want to certify uniform spectral gaps for the periodic spin-1 XXZ chain with single-ion
anisotropy $D > 0$,

```math
H_L = \sum_{j=1}^L \big(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\big)
  + D \sum_{j=1}^L (S_j^z)^2,
\qquad \Delta \ge 0,\quad D > 0,
```

on a periodic ring of $L$ spin-1 sites ($d = 3$, periodic boundary conditions $L + 1 \equiv 1$).
This generalizes `code/models/spin1_largeD/` ($\Delta = 1$) across the canonical
Schulz–Chen–Hida–Sanctuary $(\Delta, D)$ phase diagram of the spin-1 XXZ-$D$ chain.

## Physics and phase structure

In the large-$D$ trivial phase ($D > D_c(\Delta)$), the ground state is adiabatically connected
to the product state $|0, 0, \dots, 0\rangle$ with energy $E_0 \approx 0$ and a unique gapped
ground state whose lowest single-magnon ($S^z = \pm 1$) excitation approaches $\Delta_{\mathrm{gap}}
\approx D - 2$ at large $D$ (since $S_j^+ S_{j+1}^- + S_j^- S_{j+1}^+$ hops an $m = \pm 1$
excitation with bandwidth $4$, independent of $\Delta$ at first order, while second-order and
Ising-domain-wall effects shift $D_c(\Delta)$ upward with $\Delta$). Across $\Delta \ge 0$:

- $\Delta = 0$ (spin-1 XY-$D$ chain): large-$D$ to gapless XY transition near $D_c(0) \approx 0.65$.
- $\Delta = 1/2$ (easy-plane XXZ-$D$): transition near $D_c(1/2) \approx 0.85$.
- $\Delta = 2$ (easy-axis XXZ-$D$): large-$D$ to Haldane/Néel transition near $D_c(2) \approx 1.75$.
- $\Delta = 3$ (strong easy-axis XXZ-$D$): direct transition from large-$D$ to Néel near
  $D_c(3) \approx 2.9$.

## Exact reflection positivity

1. **Physical Cartesian basis (Lean 4):** With the real antisymmetric spin-1 generators
   $G_\alpha = i S^\alpha$ (`SpinOne.G`),
   ```math
   -h = G_0 \otimes G_0 + G_1 \otimes G_1 + (\sqrt{\Delta}\, G_2) \otimes (\sqrt{\Delta}\, G_2),
   \qquad o = D (S^z)^2 = D\,\mathrm{diag}(1, 1, 0),
   ```
   establishing exact reflection positivity in the physical basis with no basis change and no
   internal cell reflection ($F = I_3$) for every $\Delta \ge 0$ and $D \in \mathbb{R}$.
2. **Exact $S^z$ eigenbasis (Julia computation):** With the integer matrices `xp` $= \sqrt{2} S^x$,
   `ap` $= \sqrt{2} i S^y$, and `sz` $= S^z$ from `Spins.integer_spin_one()` and the real
   symmetric involution $R = \mathrm{antidiag}(1, -1, 1)$,
   ```math
   -h = \Delta\, \mathrm{sz} \otimes R\,\mathrm{sz}\,R
     + \tfrac{1}{2}\,\mathrm{xp} \otimes R\,\mathrm{xp}\,R
     + \tfrac{1}{2}\,\mathrm{ap} \otimes R\,\mathrm{ap}\,R,
   \qquad R o R = o,
   ```
   giving exact rational reflected reflection positivity with nonnegative weights
   $(\Delta, 1/2, 1/2)$ (or $(1/2, 1/2)$ at $\Delta = 0$), while conserving $U(1)$ total $S^z$,
   spin-flip conjugation (`flip`), and lattice reflection (`reflection = I_3`). The exact
   Gaussian-integer frame identity (`cartesian_frame`) matches `spin1_largeD`.

## Symmetries and scaling

With translation, $U(1)$ charge $S^z$, spin-flip conjugation, and lattice reflection (all blocks
real symmetric):

| Ring length $L$ | Hilbert space $3^L$ | Max real block dim | Cost |
|---:|---:|---:|---|
| 4 | 81 | $\le 6$ | $< 0.01$ s |
| 6 | 729 | $\le 18$ | $< 0.02$ s |
| 8 | 6,561 | $\le 115$ | $< 0.2$ s |
| 12 | 531,441 | $\le 6,300$ | dense heavy; sparse Ritz $\sim 15$ s |

## Candidate routes

### Route 1: Complete verified spectra at $n_0 = 4$ sites ($L = 4, 8$)
Runs in $< 0.5$ s per point, covering every even $L \ge 4$ sites, with zero coupling penalty,
and certifies strong-$D$ points (e.g. $D \gtrsim 4.5$).

### Route 2: Coupled half-length Ritz seeds at $n_0 = 6$ sites ($L = 6$ complete + $L = 12$ Ritz)
Complete verified $L = 6$ spectrum ($3^6 = 729$ states) plus sparse symmetry-block Rayleigh–Ritz
lower bounds on $Z_{12}(\beta_0)$ and $Z_{12}(2\beta_0)$ ($3^{12} = 531,441$, max real block dim
$\le 6,300$, ~15–20 s per point and $< 1.5$ GB RAM). Reaches substantially closer to the critical
line $D_c(\Delta)$ (e.g. $D \approx 2.5\text{–}3.5$) and covers every even $L \ge 6$ sites,
matching `spin1_largeD`'s $L_0 = 6$ length range at a tiny fraction of the dense $L = 12$ cost.

### Route 3: Complete verified $L = 12$ dense spectra
Multi-hour per point and memory-heavy; unnecessary when Route 2 achieves nearly identical bounds
in ~15 seconds per point.

## Chosen route

Screen Route 2 (coupled half-length $n_0 = 6$ Ritz seeds) across $\Delta \in \{0, 1/2, 2, 3\}$ and
select a clean grid of 12–16 parameter points reaching close to the $n_0 = 6$ admissibility
threshold on each anisotropy slice. Formalize the entire family and every point in Lean 4 directly
in the physical Cartesian basis (`Leaderboard.Models.SpinOneXXZLargeD`,
`Leaderboard.Chains.SpinOneXXZLargeD`, `Leaderboard.Records.SpinOneXXZLargeD`).

## Outcome

Route 2 (coupled half-length $n_0 = 6$ Ritz seeds: complete verified $L = 6$ spectra plus sparse
Rayleigh–Ritz lower bounds on $Z_{12}$ across $|S^z| \le 3$, 20/12/6 levels) succeeded cleanly
across all four anisotropy slices $\Delta \in \{0, 1/2, 2, 3\}$. Sixteen parameter points were
certified (4 per slice, reaching $D = 15/4$ at $\Delta = 0$, $D = 4$ at $\Delta = 1/2$,
$D = 17/4$ at $\Delta = 2$, and $D = 19/4$ at $\Delta = 3$) and formalized directly in the
physical Cartesian spin-1 basis in `Leaderboard.Models.SpinOneXXZLargeD`,
`Leaderboard.Chains.SpinOneXXZLargeD`, and `Leaderboard.Records.SpinOneXXZLargeD`, covering every
even $L \ge 6$ sites. Full certification ran in 2 m 55 s and full `--full` Ritz replay in
2 m 32 s (~1.57 GB peak RSS).
