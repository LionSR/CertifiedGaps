# Dimerized spin-1 bilinear–biquadratic chain (`blbq_dimerized`): route analysis

## Model

Periodic dimerized spin-1 bilinear–biquadratic (BLBQ) chain on $L$ two-spin unit cells ($N = 2L$
spins, local cell dimension $d = 9$) with biquadratic ratio $\lambda \ge 0$ and dimerization
$0 < \delta < 1$:

```math
H_L = \sum_{j=1}^L \Bigl[
  (1 + \delta)\, h^{\mathrm{BLBQ}}_{2j-1,2j}(\lambda)
  + (1 - \delta)\, h^{\mathrm{BLBQ}}_{2j,2j+1}(\lambda)
\Bigr], \qquad
h^{\mathrm{BLBQ}}_{a,b}(\lambda) = \mathbf{S}_a \cdot \mathbf{S}_b
  - \lambda\,(\mathbf{S}_a \cdot \mathbf{S}_b)^2.
```

In the standard angle parametrization $\cos\theta\,(\mathbf{S}\cdot\mathbf{S}) +
\sin\theta\,(\mathbf{S}\cdot\mathbf{S})^2$, $\lambda = -\tan\theta \ge 0$ spans the Haldane
regime ($0 \le \lambda < 1$), the critical Takhtajan–Babujian point
($\lambda = 1$, $\theta = -\pi/4$, $\mathrm{SU}(2)_2$ WZW with $c = 3/2$), and the spontaneously
dimerized regime ($\lambda > 1$, $\theta \in (-\pi/2, -\pi/4)$). At $\lambda = 0$ this reduces to
`spin1_dimerized`, and as $\lambda \to \infty$ (after rescaling) to the dimerized $\mathrm{SU}(3)$
chain. We explore four slices spanning all three regimes: $\lambda \in \{1/4, 1/2, 1, 2\}$.

## Reflection positivity

In the real Cartesian spin-1 basis $\{|x\rangle, |y\rangle, |z\rangle\}$ with real antisymmetric
generators $G_\alpha = i S^\alpha$ ($\alpha \in \{x, y, z\}$), we have
$\mathbf{S}_1 \cdot \mathbf{S}_2 = -\sum_\alpha G_\alpha \otimes G_\alpha = \mathrm{SWAP}_9 - K_9$
and $(\mathbf{S}_1 \cdot \mathbf{S}_2)^2 = I_9 + K_9$, where
$K_9 = \sum_{a,b} E_{ab} \otimes E_{ab}$ decomposes into symmetric and antisymmetric real matrices
as $`K_9 = \sum_a E_{aa}\otimes E_{aa} + \frac{1}{2}\sum_{a<b}(E_{ab}+E_{ba})\otimes(E_{ab}+E_{ba})`$
$`+ \frac{1}{2}\sum_\alpha G_\alpha \otimes G_\alpha`$.
Consequently, the single-bond BLBQ interaction satisfies the exact 10-factor real rational identity
with zero constant shift for every $\lambda \ge 0$:

```math
-h^{\mathrm{BLBQ}}(\lambda)
  = \Bigl(1 + \frac{\lambda}{2}\Bigr)\sum_{\alpha=1}^3 G_\alpha \otimes G_\alpha
  + \lambda \sum_{a=1}^3 E_{aa} \otimes E_{aa}
  + \frac{\lambda}{2}\sum_{a<b} (E_{ab} + E_{ba}) \otimes (E_{ab} + E_{ba})
  + \lambda\, I_3 \otimes I_3.
```

On a two-spin unit cell ($d = 9$) with internal cell reflection $F = \mathrm{SWAP}_9$ ($F^\top = F$,
$F^2 = I_9$), the strong intra-cell bond $o = (1 + \delta)\,h^{\mathrm{BLBQ}}(\lambda)$ satisfies
$F o F = o$, and lifting each single-site factor $A$ to $\tilde{A} = I_3 \otimes A$ gives
$F \tilde{A} F = A \otimes I_3$ and
$\tilde{A} \otimes F \tilde{A} F = (I_3 \otimes A)\otimes(A \otimes I_3)$, yielding an exact
10-factor rational reflected RP certificate for every $\lambda \ge 0$ and $0 \le \delta < 1$ with
zero frame change and zero shift. This directly defines the Lean 4 `RPRing` in
`Leaderboard.Models.SpinOneBLBQDimerized` (`refl := cellSwap`) with zero edits to `code/lean/`.

## Candidate routes

1. **Complete verified spectra at $n_0 = 2$ cells ($L = 2, 4$ cells; $N = 4, 8$ spins) in the
   Cartesian basis (chosen).**
   - *Symmetry reduction:* The two $\mathbb{Z}_2$ Cartan parity symmetries
     $P_z = \mathrm{diag}(-1, -1, 1)$ (`charge` mod 2) and $P_x = \mathrm{diag}(1, -1, -1)$
     (`symmetries = [P_x ⊗ P_x]`), cell translations, and lattice reflection `SWAP_9` split the
     4-cell ($9^4 = 6{,}561$-dimensional) Hamiltonian into 12 real symmetric blocks of maximum
     dimension 435.
   - *Scaling:* Complete dense `verified_eigen` at $L = 2$ and $L = 4$ takes ~3–4 s per point and
     $< 1.2$ GB RAM, gives uncoupled seed enclosures with radii $\sim 10^{-9}$, and feeds direct
     Cartesian-basis Lean 4 `Record.Seeded` theorems covering every even $L \ge 2$ cells ($N \ge 4$
     spins, $4 \mid N$).
   - *Reach:* Because the biquadratic term deepens the dimer singlet energy from $-2$
     ($\lambda = 0$) to $-2 - 4\lambda$, increasing $\lambda$ strongly stabilizes dimerization and
     allows $n_0 = 2$ to reach down to moderate dimerization $\delta = 3/5$ across the
     Takhtajan–Babujian ($\lambda = 1$) and spontaneously dimerized ($\lambda = 2$) slices.
2. **Coupled odd $n_0 = 3$ cell Ritz seeds ($L = 3, 6$ cells; $N = 6, 12$ spins).**
   - *Why not primary:* Requires a model-specific Lean proof of `HasSpatialMomentBoundsAll` (for
     the 10-factor BLBQ transfer operator) and sparse Lanczos on $9^6 = 531{,}441$-dimensional
     sectors; unnecessary to establish a clean first certified 2D grid across all three BLBQ
     regimes with fast complete spectra and compact Lean 4 proofs.
3. **Strong-dimer perturbation around $\delta = 1$.**
   - *Why not primary:* Operator-norm perturbation loses sharpness well above the $n_0 = 2$
     bootstrap boundary.

## Outcome

Route 1 succeeded across all four BLBQ slices $`\lambda \in \{1/4, 1/2, 1, 2\}`$, spanning the
Haldane regime, the critical Takhtajan–Babujian point ($\lambda = 1$), and the spontaneously
dimerized regime ($\lambda = 2$). All 15 points were certified via `certify.jl` (1 m 32 s, max
eigenvalue radius $3.93 \times 10^{-9}$), replayed in full via `check.jl --full` (1 m 19 s), passed
all 37 unit tests (`test/runtests.jl`, 35 s), and were formalized directly in the real Cartesian
basis in Lean 4 (`Leaderboard.Models.SpinOneBLBQDimerized` and
`Leaderboard.Records.SpinOneBLBQDimerized`), proving uniform gaps from $0.104304$ at
$(\lambda, \delta) = (1, 3/5)$ up to $5.987891$ at $(2, 9/10)$ for every even $L \ge 2$ cells
($N \ge 4$ spins, $4 \mid N$). Every slice reaches the exact $n_0 = 2$ admissibility boundary to
within $\Delta\delta = 1/20$.
