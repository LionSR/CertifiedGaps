# Ideas: spin-1/2 XYZ chain in a staggered field

## Model and physics

We consider the periodic spin-1/2 antiferromagnetic XYZ chain in a staggered longitudinal
field on an even ring of $L$ sites:

```math
H_L = \sum_{j=1}^{L} \bigl(J_x S_j^x S_{j+1}^x + J_y S_j^y S_{j+1}^y + J_z S_j^z S_{j+1}^z\bigr)
    - h \sum_{j=1}^{L} (-1)^j S_j^z,
```

with $J_x, J_y, J_z \ge 0$ and $h \in \mathbb{R}$. Unlike the isotropic staggered Heisenberg chain
(`heisenberg_staggered_field`, $J_x = J_y = J_z = 1$) and the XXZ staggered-field chain
($J_x = J_y = 1$), setting $J_x \ne J_y$ breaks continuous $U(1)$ spin-rotation symmetry completely
down to discrete $\mathbb{Z}_2$ parity $P_z = \prod_j (2 S_j^z)$.

Fixing $(J_x, J_y) = (1, 1/2)$ probes two distinct regimes as $J_z$ varies:

- **Transverse-dominant ($J_z = 0, 1/2 < J_x = 1$):** At $h = 0$ the chain lies in a gapped
  two-fold degenerate $x$-Néel phase. Turning on the staggered longitudinal field $h$ drives an
  Ising quantum phase transition into the unique-ground-state $z$-staggered paramagnetic phase.
- **Ising-like $z$-Néel ($J_z = 2, 3 > J_x = 1$):** At $h = 0$ the chain lies in a gapped
  two-fold degenerate $z$-Néel phase; any nonzero staggered field $h > 0$ explicitly lifts the
  two-fold degeneracy and produces a unique ground state with a uniform gap even at small $h$.

## Reflection-positivity structure

Conjugating every odd site of an even ring by the exact real orthogonal $\pi$-rotation about $y$,
$U = 2i S^y = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ ($U^T U = I_2$), sends
$(S^x, iS^y, S^z) \mapsto (-S^x, +iS^y, -S^z)$. Because every bond $(j, j+1)$ connects one odd
site to one even site, the rotated Hamiltonian is translation-invariant with a single-site unit
cell ($d = 2$):

```math
H_L^{\mathrm{rot}} = \sum_{j=1}^{L} h_{j,j+1}^{\mathrm{rot}} + \sum_{j=1}^{L} o_j^{\mathrm{rot}},
\qquad
-h^{\mathrm{rot}} = J_x (S^x \otimes S^x) + J_y (iS^y \otimes iS^y) + J_z (S^z \otimes S^z),
\qquad
o^{\mathrm{rot}} = -h S^z.
```

All three matrices $S^x, iS^y, S^z$ are real, $o^{\mathrm{rot}}$ is real symmetric, and
$-h^{\mathrm{rot}} = \sum_\alpha w_\alpha C_\alpha \otimes \overline{C_\alpha}$ holds with zero
energy shift and trivial internal reflection $F = I_2$ for all $J_x, J_y, J_z \ge 0$ and all
$h \in \mathbb{R}$.

## Candidate routes

1. **Complete verified spectra at $n_0 = 6$ sites ($L = 6, 12$):**
   In the rotated 1-site frame, $H_L^{\mathrm{rot}}$ commutes with translation, site reflection
   ($P = I_2$), and $\mathbb{Z}_2$ spin parity $P_z = \prod_j (2 S_j^z)$ (`charge = [0, 1]`,
   `modulus = 2`). At $L = 12$ ($2^{12} = 4096$ states), splitting by parity, momentum, and
   reflection produces 28 real symmetric blocks of maximum dimension $\approx 120$. Full verified
   diagonalization (`GapCertificates.certify_point` with `VerifiedSpectra`) takes under 1 second
   per parameter point and covers every even $L \ge 6$ sites directly with no auxiliary bridge
   step and tiny eigenvalue enclosure radii ($\lesssim 10^{-11}$).
2. **Complete verified spectra at $n_0 = 8$ sites ($L = 8, 16$):**
   At $L = 16$ ($2^{16} = 65536$ states), the same symmetries give max block dimension
   $\approx 1100$, taking several seconds per point. This could push slightly closer to the
   $x$-Néel transition at $J_z = 0, 1/2$, at the cost of much longer full-replay time and larger
   $L_0 = 8$.
3. **Coupled half-length Ritz seeds at $n_0 = 8$ or $n_0 = 10$:**
   Useful if we specifically needed to push past the $n_0 = 6$ admissibility boundary near the
   Ising transition at $J_z = 0$, but unnecessary for mapping the bulk phase diagram across all
   four $J_z$ slices, and yields a larger $L_0$ unless bridged.
4. **Free-fermion reduction:**
   At $J_z = 0$ with $h \ne 0$, the staggered $z$-field remains quadratic in Jordan–Wigner
   fermions (2-site unit cell), so $J_z = 0$ alone could be done by free fermions, but $J_z > 0$
   is genuinely interacting (four-fermion term). A unified route covering $J_z = 0, 1/2, 2, 3$ in
   the same framework is much cleaner.

## Chosen route

Use **Route 1** (complete verified spectra of $L = 6$ and $L = 12$ rings via the shared core
pipeline `GapCertificates.certify_point` with `charge = [0, 1]`, `modulus = 2`, and
`reflection = I2`), covering every even ring length $L \ge 6$ sites across $(J_x, J_y) = (1, 1/2)$
and $J_z \in \{0, 1/2, 2, 3\}$, paired with physical-frame Lean 4 `Record.Seeded` theorems in
`code/leaderboard/`.

## Outcome

**Certified (12 points + 12 physical-frame Lean 4 theorems).** Complete verified spectra at
$n_0 = 6$ ($L = 6$ and $L = 12$ rings, 14 real symmetry blocks, max block dimension $180$, max
eigenvalue enclosure radius $1.14 \times 10^{-10}$) certified all 12 points across
$(J_x, J_y) = (1, 1/2)$ and $J_z \in \{0, 1/2, 2, 3\}$ for every even ring length $L \ge 6$ sites,
with bounds ranging from $\Delta_L \ge 0.027136279$ at $(J_z, h) = (1/2, 3/8)$ up to
$\Delta_L \ge 1.734884535$ at $(J_z, h) = (3, 1/2)$. All 12 points are accompanied by
physical-frame Lean 4 `Record.Seeded` theorems in `Leaderboard.Records.XYZStaggeredField`.
`certify.jl` ran in 48.2 s, `check.jl` in 23.7 s, and `check.jl --full` in 36.2 s.
