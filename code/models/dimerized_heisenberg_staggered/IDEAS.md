# Dimerized spin-1/2 Heisenberg chain in a staggered field (`dimerized_heisenberg_staggered`): route analysis

## Model

Periodic spin-1/2 antiferromagnetic Heisenberg chain with alternating bond strengths
$1 \pm \delta$ and a staggered longitudinal magnetic field $h$ on a ring of $L$ two-spin unit
cells ($N = 2L$ spins, local cell dimension $d = 4$):

```math
H_L = \sum_{j=1}^L \Bigl[
  (1 + \delta)\, \mathbf{S}_{2j-1} \cdot \mathbf{S}_{2j}
  + (1 - \delta)\, \mathbf{S}_{2j} \cdot \mathbf{S}_{2j+1}
  - h\, (S_{2j-1}^z - S_{2j}^z)
\Bigr].
```

This two-parameter family unifies `dimerized_heisenberg` ($h = 0$, singlet-dimer phase) and
`heisenberg_staggered_field` ($\delta = 0$, Néel-polarized phase). Both perturbations open a
unique gapped ground state above the critical spin-1/2 Heisenberg chain ($\delta = h = 0$) and
cooperate smoothly across the $(\delta, h)$ quadrant (with no intervening phase transition for
$\delta, h \ge 0$). Studying $(\delta, h)$ with both $\delta > 0$ and $h > 0$ certifies uniform
gaps well inside the small-$\delta$, small-$h$ region where neither single-axis $n_0 = 4$ cell
($L = 8$ site) seed alone succeeds (e.g., $\delta \in \{1/10, 1/5\}$ with $h \in \{1/10, 1/5, 1/4\}$).

## Reflection positivity

Conjugating the second spin of every two-spin cell by the exact orthogonal $\pi$-rotation
$J = 2i S^y = \bigl(\begin{smallmatrix} 0 & 1 \\ -1 & 0 \end{smallmatrix}\bigr)$ via the cell
unitary $W = I_2 \otimes J$ ($U = W^{\otimes L}$ preserves the ring spectrum identically) sends:

- the intra-cell interaction $(1 + \delta)\,\mathbf{S}_1 \cdot \mathbf{S}_2 - h\,(S_1^z - S_2^z)$
  to the real symmetric on-site term
  ```math
  o = -(1 + \delta)\bigl(S^x \otimes S^x + (iS^y) \otimes (iS^y) + S^z \otimes S^z\bigr)
      - h\,(S^z \otimes I_2 + I_2 \otimes S^z),
  ```
  which is invariant under the cell swap $F = \mathrm{SWAP}_4$ ($F^\top = F$, $F^2 = I_4$,
  $F o F = o$) because $S^z \otimes I_2 + I_2 \otimes S^z$ is symmetric under exchanging the two
  spins of the cell;
- the inter-cell bond $(1 - \delta)\,\mathbf{S}_{2,j} \cdot \mathbf{S}_{1,j+1}$ to
  ```math
  -h_{\mathrm{bond}} = (1 - \delta) \sum_{P \in \{S^x, iS^y, S^z\}}
    (I_2 \otimes P) \otimes \bigl(F\,(I_2 \otimes P)\,F\bigr),
  ```
  which is exact rational reflected reflection positivity for all $\delta \le 1$ and all
  $h \in \mathbb{R}$.

This reuses the exact same `cellRot = 1 ⊗ₖ rot` frame equivalence and `cellSwap` reflection
structure as `CertifiedGaps.Models.DimerizedHeisenbergPhysical`, enabling a clean physical-frame
Lean 4 formalization (`physicalSpectrum_eq`) with zero edits to `code/lean/`.

## Candidate routes

1. **Complete verified spectra at $n_0 = 4$ cells ($L = 4, 8$ cells; $N = 8, 16$ spins) with
   exact $U(1)$ charge conservation (chosen).**
   - *Symmetry reduction:* The physical total magnetization $S_1^z + S_2^z$ transforms under
     $W = I_2 \otimes J$ into the conserved rotated $U(1)$ charge $q = S_1^z - S_2^z$
     (`charge = [0, 1, -1, 0]`, `modulus = 0`). The staggered field breaks global spin-flip
     symmetry $X \otimes X$, and `SWAP` reverses $q \mapsto -q$, so we block-diagonalize by
     $(Q, k)$ using exact $U(1)$ charge and cell translations (plus automatic complex-conjugate
     pairing of $k$ and $-k$ since the model is real). At $L = 8$ cells ($N = 16$ spins), the
     largest block is $Q = 0$ with dimension $\le 1{,}622$.
   - *Scaling:* Complete dense `verified_eigen` at $L = 4$ and $L = 8$ takes ~30–60 s per point
     and < 1.5 GB RAM, gives uncoupled seed enclosures with no Ritz truncation penalty, and
     directly feeds 14-step Lean 4 seeded theorems for every even $L \ge 4$ cells ($N \ge 8$
     spins, $4 \mid N$).
   - *Reach:* Because dimerization and staggered field reinforce each other, $n_0 = 4$ cells
     reaches deep into the small-$(\delta, h)$ corner (e.g., $(\delta, h) = (1/10, 1/5)$ and
     $(1/5, 1/10)$) where neither `dimerized_heisenberg` ($\delta \ge 1/4$) nor
     `heisenberg_staggered_field` ($h \ge 1/4$ at $L = 8, 16$) alone could certify at $n_0 = 4$.
2. **Coupled $n_0 = 6$ cell Ritz seeds ($L = 6$ complete, $L = 12$ sparse Ritz; 24 spins).**
   - *Scaling:* At $L = 12$ cells ($N = 24$ spins), $Q = 0$ has $\binom{24}{12} = 2{,}704{,}156$
     states ($\sim 2.25 \times 10^5$ per momentum sector, complex Hermitian for $k \notin \{0,\pi\}$).
     Feasible for single-point pushes later, but much heavier than $n_0 = 4$ and unnecessary to
     establish a comprehensive certified 2D $(\delta, h)$ phase diagram with Lean 4 proofs.
3. **Perturbation theory around the decoupled-dimer limit $\delta = 1$ or Ising limit $h \to \infty$.**
   - *Why not primary:* Operator-norm perturbation bounds are restricted to $1 - \delta \ll 1$ or
     $h \gg 1$, whereas $n_0 = 4$ exact spectra certify across small-to-moderate $(\delta, h)$
     down to $\delta = 1/10$, $h = 1/10$.

## Outcome

Route 1 succeeded cleanly across all four dimerization slices $\delta \in \{1/10, 1/5, 3/10, 1/2\}$,
yielding 12 complete verified $n_0 = 4$ cell certificates ($L = 4, 8$ cells; $N = 8, 16$ spins;
77 symmetry blocks at $L = 8$, maximum block dimension 1,620, maximum eigenvalue enclosure radius
$1.79 \times 10^{-8}$), covering **every even $L \ge 4$ cells** ($N \ge 8$ spins, $4 \mid N$):

- At $\delta = 1/10$ (where $h = 0$ is uncertifiable at $n_0 = 4$): $h = 1/2$ ($\ge 0.606632$) and
  $h = 1/4$ ($\ge 0.237208$); $h \le 3/20$ is inadmissible at $n_0 = 4$.
- At $\delta = 1/5$ (where $h = 0$ is uncertifiable at $n_0 = 4$): $h \in \{1/2, 1/4, 3/20, 1/10\}$
  ($\ge 0.641488$ down to $0.033209$); notably $(1/5, 3/20)$ and $(1/5, 1/10)$ both certify
  strictly positive uniform gaps where neither single-axis $n_0 = 4$ cell ($L = 8$ site) seed alone
  succeeds. $h = 1/20$ is inadmissible at $n_0 = 4$.
- At $\delta = 3/10$: $h \in \{1/2, 1/4, 1/10\}$ ($\ge 0.698514, 0.396667, 0.223897$).
- At $\delta = 1/2$: $h \in \{1/2, 1/4, 1/10\}$ ($\ge 0.869704, 0.649626, 0.556064$).

Every certified point also has a companion physical-frame Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.DimerizedHeisenbergStaggered` backed by
`Leaderboard.Models.DimerizedHeisenbergStaggered` (proving `physicalSpectrum_eq` with zero edits
to `code/lean/`).
