# Route analysis: two-leg 3-state quantum Potts ladder

## Model

The periodic two-leg 3-state quantum Potts ladder of $L$ rungs ($N = 2L$ qutrit sites, local rung
dimension $d = 9$, computational basis $|a, b\rangle$ with $a, b \in \{0, 1, 2\}$) in transverse
field $g > 0$ is

```math
H_L(g) = -\sum_{j=1}^L \sum_{m=1}^{2} \big(Z_{j,m} Z_{j+1,m}^\dagger + Z_{j,m}^\dagger Z_{j+1,m}\big)
  - \sum_{j=1}^L \big(Z_{j,1} Z_{j,2}^\dagger + Z_{j,1}^\dagger Z_{j,2}\big)
  - g \sum_{j=1}^L \big(X_{j,1} + X_{j,1}^\dagger + X_{j,2} + X_{j,2}^\dagger\big),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i / 3}$) and
$X |a\rangle = |(a + 1) \bmod 3\rangle$. This is the $q = 3$ generalization of the two-leg
transverse-field Ising ladder (`code/models/two_leg_tfim/`). At $g = 0$ the ladder has a
three-fold degenerate ferromagnetic ground state; as $g$ increases past a critical point
$g_c \approx 2.2\text{–}2.5$ it enters a unique-ground-state paramagnetic phase with exact
$\mathbb{S}_3$ global symmetry and leg-exchange symmetry.

In the physical computational basis with trivial internal reflection $F = I_9$, exact
reflection positivity holds with zero basis change:

```math
-h_{\mathrm{bond}} = 2(C_1 \otimes I)^{\otimes 2} + 6(C_2 \otimes I)^{\otimes 2}
  + 2(I \otimes C_1)^{\otimes 2} + 6(I \otimes C_2)^{\otimes 2},
```

where $C_1 = \mathrm{diag}(1, -1/2, -1/2)$ and $C_2 = \mathrm{diag}(0, 1/2, -1/2)$, and the
on-site rung term

```math
o = -(2 C_1 \otimes C_1 + 6 C_2 \otimes C_2) - g\big((X + X^\dagger) \otimes I + I \otimes (X + X^\dagger)\big)
```

is real symmetric with integer entries.

## Candidate routes

### Route A: Complete verified spectra at even rung seed $n_0 = 2$ ($L = 2, 4$ rungs; 4, 8 sites)

- **Mechanism:** Core `GapCertificates.certify_point` with complete verified spectra of the
  $L = 2$ ($9^2 = 81$) and $L = 4$ ($9^4 = 6{,}561$) rung rings, split by translation momentum
  and lattice reflection (`reflection = I_9`, all blocks real symmetric, max block dimension
  $\le 900$).
- **Scaling:** Roughly 5–15 seconds per parameter point and $< 1.5$ GB RAM.
- **Strengths:** Completely rigorous, fast `--full` replay, covers **every even ring length
  $L \ge 2$ rungs** ($N \ge 4$ sites), and maps directly to `RPRing.seeded` in Lean 4 in the
  physical basis with no basis change.

### Route B: Coupled half-length Ritz seeds at odd rung seed $n_0 = 3$ ($L = 3, 6$ rungs; 6, 12 sites)

- **Mechanism:** Complete verified $L = 3$ rung spectrum ($9^3 = 729$) paired with sparse
  Rayleigh–Ritz lower bounds on $L = 6$ rungs ($9^6 = 531{,}441$), plus a transfer-positivity
  proof ($T_M = A^\dagger A \succeq 0$ via entrywise nonnegativity of the shifted on-site factor
  $I - \tau \tilde{o}$, analogous to `ThreeLegIsing`).
- **Role:** Useful to push closer to $g_c$ if Route A only reaches large $g$, or to certify all
  integer $L \ge 3$ rungs.

### Route C: Perturbation around the paramagnetic limit $g \to \infty$

- **Mechanism:** At $g \to \infty$, the unperturbed on-site Hamiltonian $-g(X_1 + X_1^\dagger + X_2 + X_2^\dagger)$
  has unique ground state $|++\rangle$ (energy $-4g$ per rung) and gap $3g$ (4-fold degenerate
  single-site excitation). Norm perturbation bounds cover only $g \gg 4$.
- **Role:** Exact analytic check in `test/runtests.jl` (both the decoupled $g = 0$ ferromagnetic
  limit and the single-rung / large-$g$ limit), not competitive with Routes A and B.

## Chosen route

Scan **Route A** ($n_0 = 2$ rungs, complete verified spectra covering every even $L \ge 2$ rungs)
across $g \in \{8, 6, 5, 4, 7/2, 3, 5/2\}$ first. If Route A certifies a clean family down toward
$g \approx 3\text{–}4$, certify with Route A and pair every point with a physical-basis Lean 4
`Record.Seeded` theorem in `Leaderboard.Records.TwoLegPotts3`; also check whether Route B
($n_0 = 3$ rungs) extends significantly closer to $g_c$.

## Outcome

**Route B succeeded** and outperformed Route A decisively: while Route A ($n_0 = 2$ rungs)
reached only $g = 6$ ($\Delta_L \ge 1.135$), Route B (odd seed $n_0 = 3$ rungs: complete
verified 3-rung spectrum plus sparse Rayleigh–Ritz upper bounds across all 16 real symmetry
blocks of the 6-rung ring, enabled by `LEG_SWAP` and `CHARGE_CONJ`) certified six parameter
points down to $g = 17/4$ ($\Delta_L \ge 0.855866$ at $g = 17/4$ up to $\Delta_L \ge 7.040913$
at $g = 8$, covering **every even $L \ge 4$ rungs**, $N \ge 8$ sites). The required odd-seed
transfer positivity (`HasSpatialMomentBoundsAll`) is proved completely in Lean 4 in
`Leaderboard.Models.TwoLegPotts3`, and all six points carry companion `RPRing.seededAll`
theorems in `Leaderboard.Records.TwoLegPotts3` with zero edits to `code/lean/`.
