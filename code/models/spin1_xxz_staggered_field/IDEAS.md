# Spin-1 XXZ chain in a staggered field (`spin1_xxz_staggered_field`): route analysis

## Model

Periodic antiferromagnetic spin-1 XXZ chain in a staggered longitudinal field $h > 0$ with
anisotropy $\Delta \ge 0$ on a ring of $L$ sites ($d = 3$):

```math
H_L = \sum_{j=1}^L \bigl(S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + \Delta\, S_j^z S_{j+1}^z\bigr)
      - h \sum_{j=1}^L (-1)^j S_j^z.
```

At $h = 0$, this spans three distinct quantum phases of the spin-1 XXZ chain: the gapless XY
Luttinger-liquid phase ($\Delta = 0$, $c = 1$), the gapped symmetry-protected topological Haldane
phase ($\Delta = 1/2$), and the spontaneously dimerized / Ising Néel phase ($\Delta = 2, 3$,
twofold-degenerate ground state at $h = 0$). Turning on $h > 0$ breaks the Néel degeneracy and
opens a uniform staggered-field gap across all four anisotropies $\Delta \in \{0, 1/2, 2, 3\}$.

## Reflection positivity

In the $S^z$ basis $\{|+1\rangle, |0\rangle, |-1\rangle\}$, let $`\tilde{X} = \sqrt{2}\,S^x`$,
$`\tilde{A} = i\sqrt{2}\,S^y`$, and $S^z = \mathrm{diag}(1, 0, -1)$, all exact integer matrices ($\tilde{X}^\top = \tilde{X}$, $\tilde{A}^\top = -\tilde{A}$,
$(S^z)^\top = S^z$). Applying the exact orthogonal sublattice $\pi$-rotation
$R_1 = e^{i\pi S^y} = \mathrm{antidiag}(1, -1, 1)$ on every odd site of an even ring negates
$S^x, S^z$ and fixes $i S^y$, mapping $H_L$ unitarily to the translation-invariant 1-site ring

```math
V_L H_L V_L^\dagger = \sum_{j=1}^L h_{\mathrm{rot},\,j,j+1} + \sum_{j=1}^L (-h S_j^z), \qquad
-h_{\mathrm{rot}} = \frac{1}{2}\,\tilde{X} \otimes \tilde{X}
                  + \frac{1}{2}\,\tilde{A} \otimes \tilde{A}
                  + \Delta\, S^z \otimes S^z,
```

with real symmetric/antisymmetric bond factors, nonnegative rational weights for all $\Delta \ge 0$,
real symmetric on-site term $o = -h S^z$, trivial internal reflection $F = I_3$, and zero shift.
In Lean 4, `Leaderboard.Models.SpinOneXXZStaggeredField` defines this 1-site `RPRing` and proves
`physicalSpectrum_eq` connecting `(model Δ h).spectrum L` to the physical complex $S^z$-basis
spectrum on every even ring $L$, with zero edits to `code/lean/`.

## Candidate routes

1. **Coupled half-length $n_0 = 6$ Ritz seeds ($L = 6$ complete, $L = 12$ sparse Ritz) in the
   rotated 1-site frame (chosen).**
   - *Symmetry reduction:* The rotated bond changes $|S^z|$ by an even amount on every pair, so
     `charge = [1, 0, 1]` (`modulus = 2`, parity of $|S^z|$) is conserved at the 1-site level
     alongside site translations and trivial lattice reflection `I_3`, splitting $L = 12$
     ($3^{12} = 531{,}441$ states) into 14 real symmetric blocks of maximum dimension 22,156.
   - *Scaling:* Complete `verified_eigen` at $L = 6$ ($3^6 = 729$) takes $< 0.2$ s; sparse
     `partial_ring_spectrum` at $L = 12$ (10 levels per block) takes ~15–20 s per point and
     $< 1.5$ GB RAM, covering every even $L \ge 6$ sites with direct physical-frame Lean 4 records.
   - *Reach:* Reaches deep into small staggered fields, especially in the easy-axis Néel regime
     ($\Delta = 2, 3$) where the Néel order parameter already gaps excitations and small $h$ locks
     the unique ground state.
2. **Complete $n_0 = 4$ spectra ($L = 4, 8$).**
   - *Why not primary:* Much shorter seed length ($L = 4$ vs $6$) fails at moderate fields, while
     coupled $n_0 = 6$ is fast (~15–20 s/point) and extends much closer to $h = 0$.
3. **Large-$h$ perturbation around the classical Néel product state.**
   - *Why not primary:* Operator-norm bounds are only non-trivial for large $h \gg \max(1, \Delta)$.

## Outcome

Route 1 succeeded across all four anisotropy regimes $`\Delta \in \{0, 1/2, 2, 3\}`$. All 19 points
were certified via `certify.jl` (8 m 52 s, 6-site max eigenvalue radius $3.84 \times 10^{-11}$,
10 Ritz levels per 12-site block, $10^{-8}$ defect pad), replayed with fresh 12-site Ritz bounds
via `check.jl --full` (7 m 36 s), passed all 52 unit tests (`test/runtests.jl`, 57 s), and were
formalized in the physical complex $S^z$ frame in Lean 4
(`Leaderboard.Models.SpinOneXXZStaggeredField` proving `physicalSpectrum_eq` and
`Leaderboard.Records.SpinOneXXZStaggeredField`), certifying uniform gaps for every even $L \ge 6$
sites down to $h = 2$ ($\Delta = 0$), $h = 5/4$ ($\Delta = 1/2$), $h = 1/16$ ($\Delta = 2$), and
$h = 1/32$ ($\Delta = 3$).
