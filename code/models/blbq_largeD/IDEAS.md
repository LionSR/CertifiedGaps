# Spin-1 bilinear–biquadratic chain with single-ion anisotropy (`blbq_largeD`): route analysis

## Model

Periodic spin-1 bilinear–biquadratic (BLBQ) chain with uniaxial single-ion anisotropy $D > 0$ on
a ring of $L$ sites (local dimension $d = 3$):

```math
H_L = \sum_{j=1}^L \Bigl[
  \mathbf{S}_j \cdot \mathbf{S}_{j+1}
  - \lambda\, (\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2
\Bigr] + D \sum_{j=1}^L (S_j^z)^2, \qquad \lambda \ge 0,\ D > 0.
```

At $\lambda = 0$ this reduces to `spin1_largeD`. At $D = 0$ it is the canonical spin-1 BLBQ chain
($\tan\theta = -\lambda$): $\lambda \in (0, 1)$ lies in the Haldane phase (`blbq_haldane`),
$\lambda = 1$ is the integrable Takhtajan–Babujian critical point ($\theta = -\pi/4$, $c = 3/2$),
and $\lambda > 1$ lies in the spontaneously dimerized phase. Positive single-ion anisotropy $D$
drives all three regimes into the unique-ground-state large-$D$ gapped phase. We study four
representative slices spanning all three BLBQ regimes: $\lambda \in \{1/4, 1/2, 1, 2\}$.

## Reflection positivity

In the unrotated Cartesian spin-1 basis $|x\rangle, |y\rangle, |z\rangle$ (zero frame change,
zero constant shift, trivial internal reflection $F = I_3$), let $G_\alpha = i S^\alpha$
($\alpha \in \{x, y, z\}$) be the three real antisymmetric generators $(G_\alpha)_{ab} = -\varepsilon_{\alpha ab}$,
so $-\mathbf{S}_1 \cdot \mathbf{S}_2 = \sum_\alpha G_\alpha \otimes G_\alpha = K - \mathrm{SWAP}_9$
with $K = \sum_{a,b} |a,a\rangle\langle b,b| = 3 P_0$. Since $\mathrm{SWAP}_9^2 = I_9$,
$K\,\mathrm{SWAP}_9 = K$, and $K^2 = 3K$, we have the exact identity

```math
(\mathbf{S}_1 \cdot \mathbf{S}_2)^2 = (\mathrm{SWAP}_9 - K)^2 = I_9 + K.
```

Decomposing $K = \sum_{a,b} E_{ab} \otimes E_{ab}$ into diagonal projectors $E_{aa}$, symmetric
pairs $S_{ab} = E_{ab} + E_{ba}$ ($a < b$), and antisymmetric pairs $E_{ab} - E_{ba} = \pm G_\gamma$
gives the exact 10-factor rational reflection-positivity identity with **no constant shift**:

```math
-h = \Bigl(1 + \frac{\lambda}{2}\Bigr) \sum_{\alpha=1}^3 G_\alpha \otimes G_\alpha
     + \lambda\, I_3 \otimes I_3
     + \lambda \sum_{a=1}^3 E_{aa} \otimes E_{aa}
     + \frac{\lambda}{2} \sum_{1 \le a < b \le 3} S_{ab} \otimes S_{ab},
```

with nonnegative rational weights for all $\lambda \ge 0$ and exact diagonal real symmetric
on-site term $o = D\,(S^z)^2 = D\,\mathrm{diag}(1, 1, 0)$. This directly defines the Lean 4
`RPRing` in `Leaderboard.Models.SpinOneBLBQLargeD` with zero edits to `code/lean/`.

## Candidate routes

1. **Coupled half-length Ritz seeds at $n_0 = 6$ ($L = 6$ complete, $L = 12$ sparse Ritz) in the
   Cartesian basis (chosen).**
   - *Symmetry reduction:* The Cartesian Hamiltonian conserves $\mathbb{Z}_2$ parity
     `charge = [1, 1, 0]` (`modulus = 2`, i.e., $e^{i\pi \sum_j S_j^z}$), the on-site $\mathbb{Z}_2$
     involution `SWAP_XY` ($|x\rangle \leftrightarrow |y\rangle$), translations, and trivial
     lattice reflection $I_3$. At $L = 6$ ($3^6 = 729$ states), complete `verified_eigen` takes
     $< 0.05$ s. At $L = 12$ ($3^{12} = 531{,}441$ states), these symmetries produce 28 real
     symmetric blocks of maximum dimension $\le 11{,}200$.
   - *Scaling:* Rigorous sparse Rayleigh–Ritz upper bounds (`RitzBounds.partial_ring_spectrum`,
     12 lowest levels per block across all 28 real blocks) run in ~20–25 s per point and
     $< 1.7$ GB RAM, giving rigorous coupled seed defects $(\varepsilon_{\mathrm{s}}, \varepsilon_\tau)$
     for every even $L \ge 6$ sites and directly feeding 14-step Lean 4 `Record.Seeded` theorems.
2. **Complete dense spectra at $n_0 = 6$ ($L = 6, 12$) in the $S^z$ basis (with $U(1)$ charge).**
   - *Why not primary:* In the $S^z$ basis, the biquadratic term has off-diagonal entries
     involving $\sqrt{2}$ in $S^x, S^y$ (though $(\mathbf{S}_1\cdot\mathbf{S}_2)^2$ itself is
     rational in the $S^z$ basis, its reflection-positivity factors in the $S^z$ basis are not
     purely real symmetric/antisymmetric without a basis change to Cartesian). Working directly
     in the Cartesian basis keeps the exact 10-factor RP identity and the spectral calculation
     in the exact same frame as the Lean 4 theorem, and coupled Ritz at $L = 12$ takes seconds.
3. **Complete spectra at $n_0 = 4$ ($L = 4, 8$).**
   - *Why not primary:* $n_0 = 4$ is much weaker near the large-$D$ transition ($D_c(\lambda)$
     grows with $\lambda$), whereas coupled $n_0 = 6$ reaches substantially smaller $D$ and much
     sharper bounds in only ~20 s per point.

## Outcome

Route 1 succeeded cleanly across all four BLBQ regimes ($\lambda \in \{1/4, 1/2, 1, 2\}$),
yielding 16 coupled half-length $n_0 = 6$ Ritz certificates (complete verified 6-site spectrum
with max eigenvalue radius $3.70 \times 10^{-11}$, plus rigorous 12-site Rayleigh–Ritz upper
bounds on the lowest 12 levels of all 28 real symmetry blocks, padded by $10^{-8}$), covering
**every even $L \ge 6$ sites**:

- Haldane BLBQ ($\lambda = 1/4$): $D \in \{6, 5, 9/2, 4\}$ ($\Delta_L \ge 1.796178$ down to
  $0.122787$; $D = 7/2$ fails at coupled $n_0 = 6$).
- Moderate biquadratic ($\lambda = 1/2$): $D \in \{6, 5, 9/2, 17/4\}$ ($\Delta_L \ge 1.842899$ down
  to $0.367764$; $D = 4$ fails at coupled $n_0 = 6$).
- Takhtajan–Babujian critical coupling ($\lambda = 1$): $D \in \{7, 6, 5, 9/2\}$
  ($\Delta_L \ge 2.640978$ down to $0.376825$; $D = 4$ fails at coupled $n_0 = 6$).
- Dimerized BLBQ ($\lambda = 2$): $D \in \{8, 7, 6, 11/2\}$ ($\Delta_L \ge 3.218778$ down to
  $0.593715$).

Every certified point also has a companion Cartesian-basis Lean 4 `Record.Seeded` theorem in
`Leaderboard.Records.SpinOneBLBQLargeD` backed by `Leaderboard.Models.SpinOneBLBQLargeD` (proving
`oc_eq` and `bondMatrix_eq` with zero edits to `code/lean/`).
