# Quantum XYZ chain in a magnetic field: route analysis

We want to certify uniform spectral gaps for the periodic spin-1/2 XYZ chain in a uniform
longitudinal magnetic field,

```math
H_L = \sum_{j=1}^L \big(J_x X_j X_{j+1} + J_y Y_j Y_{j+1} + J_z Z_j Z_{j+1}\big)
  - h \sum_{j=1}^L Z_j,
```

with Pauli matrices $X, Y, Z$ on a periodic ring of $L$ spin-1/2 sites (one site per unit cell),
in the reflection-positive sign sector $J_x \le 0$, $J_y \ge 0$, $J_z \le 0$, and $h > 0$.

## Why this model

Setting $J_z = 0$ recovers the free-fermion XY chain in a field (`code/models/xy_field/`), and
setting $J_y = J_z = 0$ recovers the transverse-field Ising chain (`code/models/tfim_free_fermions/`).
Turning on $J_z < 0$ introduces a quartic four-fermion interaction $(2n_j - 1)(2n_{j+1} - 1)$ under
the Jordan–Wigner mapping, breaking free-fermion solvability, while $h \ne 0$ breaks Baxter's
zero-field Bethe-ansatz integrability. In the physical $Z$ basis, the model is reflection positive
without any basis change or internal cell reflection ($F = I$):

```math
-h_{\mathrm{bond}} = (-J_x)\, X \otimes X + J_y\, (iY) \otimes (iY) + (-J_z)\, Z \otimes Z,
\qquad o = -h Z,
```

where $X$, $iY$, and $Z$ are real integer matrices, $o$ is real symmetric, and the weights
$-J_x, J_y, -J_z \ge 0$ are exact rationals. Under a sublattice $\pi$-rotation about the $y$ axis
on odd sites, the same Hamiltonian is unitarily equivalent to the antiferromagnetic XYZ chain
with couplings $(|J_x|, J_y, |J_z|)$ in a staggered $z$-field.

## Symmetries and scaling

Because $X \otimes X$, $Y \otimes Y$, $Z \otimes Z$, and $Z$ all preserve the parity of the number
of down spins, the 1-site `RingModel` ($d = 2$) has:

- exact $\mathbb{Z}_2$ parity charge `charge = [0, 1]`, `modulus = 2`;
- translation symmetry (momenta $k = 0, \dots, L - 1$, paired as $\pm k$);
- lattice reflection $j \mapsto -j$ with trivial on-site map $P = I$ (the bond is real symmetric
  and swap-invariant), making every momentum block real symmetric.

Because $h > 0$ breaks $Z \to -Z$ spin inversion, `flip = nothing`. The resulting real-block sizes
scale as:

| Ring length $L$ | Hilbert space $2^L$ | Real blocks | Max block dim | Dense `verified_eigen` cost |
|---:|---:|---:|---:|---|
| 6 | 64 | 8 | $\le 10$ | $< 0.05$ s |
| 8 | 256 | 10 | $\le 22$ | $< 0.1$ s |
| 12 | 4,096 | 14 | $\le 184$ | $< 0.5$ s |
| 16 | 65,536 | 18 | $\le 2,080$ | $\sim 15$ s, $\sim 250$ MB |
| 20 | 1,048,576 | 22 | $\le 26,300$ | dense infeasible; Ritz $\sim 30$ s |

## Candidate routes

### Route 1: Free-fermion closed form
Used by `tfim_free_fermions` and `xy_field` to reach $n_0 = 128$. Fails here because $J_z \ne 0$
makes the model genuinely interacting (quartic in Jordan–Wigner fermions).

### Route 2: Perturbation around $J_z = 0$ (`xy_field`) or $J_x = J_y = 0$ (classical Ising)
Weyl or Peierls–Bogoliubov bounds around a solvable limit add an error growing as
$O(\beta_0 n_0 |J_z|)$ to $\log Z_{2n_0}(\beta_0)$. Since the doubling criterion requires
$\varepsilon_{\mathrm{s}}, \varepsilon_\tau \lesssim 0.127$, this only covers tiny interactions
$|J_z| \lesssim 10^{-2}$ and cannot certify order-one $J_z$.

### Route 3: Complete verified ring spectra (`VerifiedSpectra`) at $n_0 = 6$ or $n_0 = 8$
At $n_0 = 8$ ($L = 8, 16$), all 18 real symmetry blocks of $L = 16$ have dimension at most
$2,080$, so full verified eigendecomposition (`CertifiedGaps.GapCertificates.certify_point`) runs
in roughly 15 seconds per parameter point within $< 1$ GB RAM. This yields uncoupled enclosures of
$P_{\mathrm{s}}(8, \beta_0)$ and $P_\tau(16, \beta_0)$ with no coupling penalty, directly proves
every even $L \ge 8$ (or $L \ge 6$ at $n_0 = 6$), and matches a direct `Leaderboard.RPRing.seeded`
Lean 4 theorem with $L_0 = n_0$ and zero changes to `code/lean/`.

### Route 4: Coupled half-length Ritz seeds (`RitzBounds`) at $n_0 = 10$
Complete spectrum at $L = 10$ ($2^{10} = 1,024$) combined with sparse Rayleigh–Ritz upper bounds on
$L = 20$ (22 real blocks, max dim $\approx 26,300$). Feasible in roughly 30 s per point and
$< 1.5$ GB RAM if needed to reach points closer to a gap-closing transition, at the cost of the
coupled thermal defect penalty $P_\tau(20, \beta_0) \ge P_{\mathrm{s}}(10, 2\beta_0) P_\tau(10, \beta_0)^2$.

## Chosen route

Use **Route 3** (complete verified spectra via the shared core `GapCertificates.certify_point`,
with `n0 = 8` for sharp uncoupled seeds covering every even $L \ge 8$, or `n0 = 6` where already
tight) after a floating-point scan across a 2D grid of genuinely interacting couplings
($J_x < 0$, $J_y > 0$, $J_z < 0$, $h > 0$) to locate the phase boundary and pick informative
parameter points. Formalize the `RPRing` model (`Leaderboard.Models.XYZField`), 14-step chains,
and `Record.Seeded` theorems for every certified point in Lean 4.

## Outcome

**Succeeded via Route 3 (complete verified spectra at $n_0 = 8$) + Lean 4 formalization.**
Screening $(J_x, J_y) = (-1, 1/2)$ across $J_z \in \{-1/4, -1/2, -1\}$ and
$h \in \{1/8, 1/4, 1/2, 3/4, 1, 3/2\}$ identified 12 genuinely anisotropic, interacting parameter
points admissible at $n_0 = 8$ ($L = 8, 16$ complete verified spectra; 18 real blocks at $L = 16$,
max dim $2{,}068$, max eigenvalue radius $4.61 \times 10^{-8}$):

- $J_z = -1/4$: $h \in \{3/2, 1, 3/4\}$ ($\Delta_L \ge 1.612896, 0.697470, 0.177276$);
- $J_z = -1/2$: $h \in \{3/2, 1, 3/4, 1/2\}$ ($\Delta_L \ge 2.279594, 1.297765, 0.760812, 0.080482$);
- $J_z = -1$: $h \in \{3/2, 1, 3/4, 1/2, 1/4\}$ ($\Delta_L \ge 3.671157, 2.590447, 1.971984, 1.247001, 0.207098$).

All 12 certificates were generated in 20 m 47 s (1.35 GB peak RSS), verified by `check.jl` (22.5 s)
and `check.jl --full`, and formalized in Lean 4 (`Leaderboard.Models.XYZField`,
`Leaderboard.Chains.XYZField`, `Leaderboard.Records.XYZField`, audited with standard axioms only
and replayed in `leanchecker`). Smaller fields ($h = 1/2$ at $J_z = -1/4$, $h = 1/4$ at
$J_z = -1/2$, $h = 1/8$ at $J_z = -1$) are not admissible at $n_0 = 8$ and would require Route 4
($n_0 = 10$ coupled Ritz) or larger seeds.
