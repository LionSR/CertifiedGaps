# Kondo necklace

Certified uniform spectral gaps for the periodic Kondo necklace, a spin-½ chain with a spin-½ local
moment on every site: Doniach's XY version ($D = 0$) and the $\mathrm{SU}(2)$ version ($D = 1$). The
bounds hold for every even ring of $L \ge n_0$ cells. For each point Lean 4 proves the gap of the
physical Hamiltonian from the two seed inequalities certified in Julia. Nothing is claimed below
$J = 4/5$ ($D = 0$) or $J = 1$ ($D = 1$), so the bounds do not decide whether a gap opens at every
$J > 0$.

| $(D, J)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(0, 4)$ | $(4, 5/2)$ | $1.951980$ | even $L \ge 4$ cells |
| $(0, 3)$ | $(4, 3)$ | $1.257739$ | even $L \ge 4$ cells |
| $(0, 2)$ | $(4, 17/4)$ | $0.620179$ | even $L \ge 4$ cells |
| $(0, 3/2)$ | $(4, 23/4)$ | $0.300981$ | even $L \ge 4$ cells |
| $(0, 5/4)$ | $(8, 21/2)$ | $0.346575$ | even $L \ge 8$ cells |
| $(0, 1)$ | $(8, 13)$ | $0.165505$ | even $L \ge 8$ cells |
| $(0, 9/10)$ | $(8, 59/4)$ | $0.095399$ | even $L \ge 8$ cells |
| $(0, 4/5)$ | $(8, 73/4)$ | $0.015418$ | even $L \ge 8$ cells |
| $(1, 4)$ | $(4, 5/2)$ | $1.828368$ | even $L \ge 4$ cells |
| $(1, 3)$ | $(4, 3)$ | $1.132763$ | even $L \ge 4$ cells |
| $(1, 2)$ | $(4, 9/2)$ | $0.476825$ | even $L \ge 4$ cells |
| $(1, 3/2)$ | $(8, 19/2)$ | $0.420141$ | even $L \ge 8$ cells |
| $(1, 5/4)$ | $(8, 45/4)$ | $0.241496$ | even $L \ge 8$ cells |
| $(1, 11/10)$ | $(8, 13)$ | $0.140817$ | even $L \ge 8$ cells |
| $(1, 1)$ | $(8, 15)$ | $0.075493$ | even $L \ge 8$ cells |

## Model

On a periodic ring of $L$ cells, each with a chain spin $\mathbf{t}_j$ and a local moment $\mathbf{S}_j$
(cell dimension $d = 4$, $N = 2L$ spins),

```math
H_L = \sum_{j=1}^L \big(t_j^x t_{j+1}^x + t_j^y t_{j+1}^y + D\, t_j^z t_{j+1}^z\big)
  + J \sum_{j=1}^L \mathbf{S}_j \cdot \mathbf{t}_j , \qquad D \ge 0,
```

with spin-½ operators (not Pauli matrices) and unit chain coupling. Lengths $L$ and $n_0$ count cells.

## Reflection positivity

Let $X = S^x$, $A = iS^y$, $Z = S^z$ (real) act on the chain spin, and let
$F = \sigma^y \otimes \sigma^y$ be the cell reflection. Then $F X F = -X$, $F A F = A$, $F Z F = -Z$, so in
the physical frame

```math
-h = X \otimes F X F + A \otimes F A F + D\, Z \otimes F Z F, \qquad F o F = o,
```

with weights $1, 1, D \ge 0$ and the real on-site term $o = J\,\mathbf{S} \cdot \mathbf{t}$. The sign and size
of $J$ do not matter, because the Kondo term does not cross the mirror. `KondoNecklace.necklace_rp`
checks the identity in exact rationals. In Lean, `Leaderboard.Models.KondoNecklace` uses the
checkerboard-rotated `RPRing`, and `physicalSpectrum_eq` proves that it has the spectrum of the
physical ring for every $D \ge 0$, every real $J$ and every even $L$.

## Seeds and certified bounds

*Complete* seeds use the complete verified spectra of 4 and 8 cells (8 and 16 spins). *Coupled*
seeds use the complete spectrum of 8 cells and an upper bound $E$ on the ground energy of 16 cells:
$Z_{16}(\beta) \ge e^{-\beta E}$ enters `coupled_seed_bounds`, which needs only lower bounds on
$Z_{16}$. $E$ is the exact Rayleigh quotient of a stored integer matrix-product state. Defects are
rounded up, bounds and estimates down; $\Delta_8$ is the gap of the 8-cell ring (floating point).

| $D$ | $J$ | seed | $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | Interval $\Delta_L \ge$ | Lean $\Delta_L >$ | $\Delta_8$ |
|---:|---:|---|---|---:|---:|---:|---:|---:|
| $0$ | $4$ | complete | $(4, 5/2)$ | $0.0015211136$ | $0.0028620935$ | $1.951980$ | $1.951957$ | $3.4886$ |
| $0$ | $3$ | complete | $(4, 3)$ | $0.0043311878$ | $0.0087070931$ | $1.257739$ | $1.257720$ | $2.4867$ |
| $0$ | $2$ | complete | $(4, 17/4)$ | $0.0201391549$ | $0.0201869252$ | $0.620179$ | $0.620166$ | $1.4854$ |
| $0$ | $3/2$ | complete | $(4, 23/4)$ | $0.0601546377$ | $0.0290362301$ | $0.300981$ | $0.300971$ | $0.9875$ |
| $0$ | $5/4$ | coupled | $(8, 21/2)$ | $0.0049691440$ | $0.0099135946$ | $0.346575$ | $0.346570$ | $0.7412$ |
| $0$ | $1$ | coupled | $(8, 13)$ | $0.0206465506$ | $0.0408668202$ | $0.165505$ | $0.165500$ | $0.5002$ |
| $0$ | $9/10$ | coupled | $(8, 59/4)$ | $0.0395101085$ | $0.0774591673$ | $0.095399$ | $0.095395$ | $0.4067$ |
| $0$ | $4/5$ | coupled | $(8, 73/4)$ | $0.0798469973$ | $0.1533184508$ | $0.015418$ | $0.015415$ | $0.3164$ |
| $1$ | $4$ | complete | $(4, 5/2)$ | $0.0026150861$ | $0.0034559586$ | $1.828368$ | $1.828346$ | $3.4265$ |
| $1$ | $3$ | complete | $(4, 3)$ | $0.0077378959$ | $0.0114608886$ | $1.132763$ | $1.132745$ | $2.4117$ |
| $1$ | $2$ | complete | $(4, 9/2)$ | $0.0396651609$ | $0.0226584459$ | $0.476825$ | $0.476812$ | $1.3957$ |
| $1$ | $3/2$ | coupled | $(8, 19/2)$ | $0.0035122555$ | $0.0070121739$ | $0.420141$ | $0.420135$ | $0.8949$ |
| $1$ | $5/4$ | coupled | $(8, 45/4)$ | $0.0121573479$ | $0.0241668936$ | $0.241496$ | $0.241491$ | $0.6525$ |
| $1$ | $11/10$ | coupled | $(8, 13)$ | $0.0275626258$ | $0.0543655522$ | $0.140817$ | $0.140813$ | $0.5129$ |
| $1$ | $1$ | coupled | $(8, 15)$ | $0.0489743535$ | $0.0955502188$ | $0.075493$ | $0.075490$ | $0.4236$ |

## Reproduce

Run from the repository root with Julia 1.12:

```sh
# All 15 certificates (or pass point indices, e.g. `certify.jl 1 5`):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/kondo_necklace/certify.jl

# Fast check: exact RP, hashes, exact 16-cell energies, seeds from the stored log Z, bounds (35 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/kondo_necklace/check.jl

# Full replay, every ring spectrum recomputed (3 min 24 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/kondo_necklace/check.jl --full

# Tests (19, 18 s):
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/kondo_necklace/test/runtests.jl
```

## What is rigorous

- **Exact:** the reflection-positivity identity and the model symmetries (rationals); the 16-cell
  energy (`src/TrialEnergy.jl`, `Nemo` integer matrices, no rounding).
- **Verified spectra:** the rings of 4 and 8 cells are enclosed by `CertifiedGaps.VerifiedSpectra`,
  under IEEE binary64 arithmetic with the standard $\gamma_n$ bound for BLAS products, and $\log Z$ is
  summed in interval arithmetic.
- **Doubling:** `CertifiedGaps.Recurrence` in exact rationals and intervals. Lean proves the step
  from the seeds to all even $L \ge n_0$ with the axioms `propext`, `Classical.choice`, `Quot.sound`;
  the seed inequalities are hypotheses there.
- **Not trusted:** the origin of the trial states. They are compressed DMRG states (bond dimension
  64, rounded to integers); a poor state only weakens the bound.
- The stored defects are padded by $10^{-9}$, since LAPACK eigenvectors vary between platforms.

## Layout

- `IDEAS.md`: route analysis and outcome.
- `src/KondoNecklace.jl`: model, RP data, points, certificates, checks.
- `src/TrialEnergy.jl`: exact energy of an integer matrix-product state on the folded ring.
- `certify.jl`, `check.jl`, `test/runtests.jl`.
- `results/`: symlink to `../../../data/models/kondo_necklace/`, with 15 certificates, `summary.json`
  and 8 trial states `trial_state_*.json.gz` (their SHA-256 is recorded in the certificates).
