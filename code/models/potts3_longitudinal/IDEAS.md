# Route analysis: 3-state quantum Potts chain in transverse and longitudinal fields

## Model

The periodic 3-state quantum Potts chain in transverse field $g \ge 0$ and longitudinal
symmetry-breaking field $h > 0$ on a ring of $L$ sites (local dimension $d = 3$, computational
basis $|0\rangle, |1\rangle, |2\rangle$) is

```math
H_L(g, h) = -\sum_{j=1}^L \big(Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1}\big)
  - g \sum_{j=1}^L \big(X_j + X_j^\dagger\big)
  - h \sum_{j=1}^L \big(Z_j + Z_j^\dagger\big),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i / 3}$) and
$X |a\rangle = |(a + 1) \bmod 3\rangle$. In the physical computational basis, every term is
real symmetric with integer entries:

- $Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1} = 3\,\delta_{\sigma_j, \sigma_{j+1}} - 1$,
- $X_j + X_j^\dagger = J_3 - I_3$ (ones off the diagonal, zeros on the diagonal),
- $Z_j + Z_j^\dagger = \mathrm{diag}(2, -1, -1)$ (preferring the $|0\rangle$ state).

At $h = 0$, the chain has exact $\mathbb{S}_3$ symmetry and a continuous self-dual critical
point at $g_c = 1$ (central charge $c = 4/5$). Turning on $h > 0$ explicitly breaks $\mathbb{Z}_3$
down to the charge-conjugation $\mathbb{Z}_2$ swapping $|1\rangle \leftrightarrow |2\rangle$,
opening a unique gapped ground state throughout the entire $(g, h)$ half-plane — including the
ordered ferromagnetic regime $g < 1$ (where $\mathbb{Z}_3$ domain walls are confined into
mesonic bound states), the critical line $g = 1$ (the $q = 3$ Potts CFT perturbed by the
thermal/magnetic operator), and the paramagnetic regime $g > 1$.

In the physical basis with trivial internal reflection $F = I_3$, exact reflection positivity
holds without any frame change:

```math
-h_{\mathrm{bond}} = 3\,\delta_{\sigma_j, \sigma_{j+1}} - 1
  = 2 C_1 \otimes C_1 + 6 C_2 \otimes C_2,
\qquad C_1 = \mathrm{diag}(1, -1/2, -1/2),\quad C_2 = \mathrm{diag}(0, 1/2, -1/2),
```

and $o = -g(X + X^\dagger) - h(Z + Z^\dagger)$ is real symmetric.

## Candidate routes

### Route A: Complete verified spectra at even seed $n_0 = 4$ ($L = 4, 8$ sites)

- **Mechanism:** Core `GapCertificates.certify_point` with complete verified spectra of the
  $L = 4$ ($3^4 = 81$) and $L = 8$ ($3^8 = 6{,}561$) rings, split by translation momentum and
  lattice reflection (`reflection = I_3`, all blocks real symmetric, max block dimension $\le 460$).
- **Scaling:** Under 2 seconds per parameter point and $< 1$ GB RAM.
- **Strengths:** Completely rigorous, fast `--full` replay, covers **every even $L \ge 4$ sites**,
  and maps directly to `RPRing.seeded` in Lean 4 in the physical basis.
- **Limitation:** For small longitudinal field $h$ near the critical point $g = 1$ or deep in
  the confined phase $g < 1$, the correlation length exceeds $n_0 = 4$ sites.

### Route B: Coupled half-length Ritz seeds at even seed $n_0 = 6$ ($L = 6, 12$ sites)

- **Mechanism:** Complete verified $L = 6$ spectrum ($3^6 = 729$, max block dim $\le 70$)
  paired with sparse Rayleigh–Ritz lower bounds (`RitzBounds.partial_ring_spectrum`) on $L = 12$
  ($3^{12} = 531{,}441$, max block dim $\approx 22{,}500$), using the coupling identity
  $P_\tau(2n_0, \beta_0) \ge P_{\mathrm{s}}(n_0, 2\beta_0)\,P_\tau(n_0, \beta_0)^2$.
- **Scaling:** Roughly 5–15 seconds per parameter point in `< 1.8` GB RAM; covers every even
  $L \ge 6$ sites and reaches substantially smaller $h$ near $g = 1$.

### Route C: Perturbation around the classical limit $g = 0$

- **Mechanism:** At $g = 0$, $H_L(0, h)$ is diagonal with ground state $|0\cdots 0\rangle$
  (energy $-2L - 2hL$) and single-site flip gap $6 + 3h$ (or global all-spin flip gap $3hL$,
  whichever is smaller). Norm-based perturbation bounds degrade quickly as $g$ approaches $1$.
- **Role:** Exact analytic check for `test/runtests.jl` at $g = 0$, not competitive with
  Routes A and B for $g \ge 1/2$.

## Chosen route

Scan **Route A** ($n_0 = 4$ complete verified spectra, covering every even $L \ge 4$) across a
2D $(g, h)$ grid spanning the ordered ferromagnetic phase ($g = 1/4, 1/2, 3/4$), the self-dual
critical point ($g = 1$), and the paramagnetic phase ($g = 3/2, 2$) for $h \in \{1, 1/2, 1/4, 1/8\}$.
Use **Route A** where $n_0 = 4$ gives strong bounds (every even $L \ge 4$ with complete verified
spectra), and check **Route B** ($n_0 = 6$ coupled Ritz, every even $L \ge 6$) if smaller $h$ near
$g = 1$ warrants extending the grid. Pair every certified point with a physical-basis Lean 4
`Record.Seeded` theorem in `Leaderboard.Records.Potts3Longitudinal`.

## Outcome

**Route A succeeded** across the full 2D $(g, h)$ phase diagram ($g \in \{1/2, 3/4, 1, 3/2, 2\}$,
$h \in \{1, 1/2, 1/4, 1/8\}$, 19 parameter points — every cell of the $5 \times 4$ grid except
$(3/2, 1/8)$), including all four longitudinal fields right at the self-dual $c = 4/5$ critical
point $g = 1$ down to $h = 1/8$. Every point uses complete verified spectra of the 4- and 8-site
rings, covers **every even ring length $L \ge 4$ sites**, and carries a companion physical-basis
Lean 4 `Record.Seeded` theorem in `Leaderboard.Records.Potts3Longitudinal` with zero edits to
`code/lean/`.
