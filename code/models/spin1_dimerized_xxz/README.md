# Dimerized spin-1 XXZ chain

This directory certifies uniform spectral gap lower bounds for the periodic dimerized spin-1
XXZ chain across six anisotropy values $\Delta \in \{0, 1/2, 3/2, 2, 5/2, 3\}$ flanking the
isotropic point $\Delta = 1$ (`spin1_dimerized`) and dimerizations $\delta \in \{19/20, 9/10, 17/20\}$.
All 12 parameter points use complete verified spectra of the 2- and 4-cell rings ($4$ and $8$
spins) and cover **every even ring length $L \ge 2$ cells** ($N \ge 4$ spins). Every point also
carries a companion Lean 4 theorem in `Leaderboard.Records.SpinOneDimerizedXXZ` stated directly
in the physical Cartesian spin-1 basis.

| parameter | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $\Delta = 0, \delta = 19/20$ | $(2, 31/4)$ | $0.240169$ | every even $L \ge 2$ cells |
| $\Delta = 0, \delta = 9/10$ | $(2, 15/2)$ | $0.035415$ | every even $L \ge 2$ cells |
| $\Delta = 1/2, \delta = 19/20$ | $(2, 5)$ | $0.530733$ | every even $L \ge 2$ cells |
| $\Delta = 1/2, \delta = 9/10$ | $(2, 9/2)$ | $0.314580$ | every even $L \ge 2$ cells |
| $\Delta = 1/2, \delta = 17/20$ | $(2, 19/4)$ | $0.104413$ | every even $L \ge 2$ cells |
| $\Delta = 3/2, \delta = 19/20$ | $(2, 15/4)$ | $0.728680$ | every even $L \ge 2$ cells |
| $\Delta = 3/2, \delta = 9/10$ | $(2, 13/4)$ | $0.438416$ | every even $L \ge 2$ cells |
| $\Delta = 3/2, \delta = 17/20$ | $(2, 13/4)$ | $0.149968$ | every even $L \ge 2$ cells |
| $\Delta = 2, \delta = 19/20$ | $(2, 4)$ | $0.518404$ | every even $L \ge 2$ cells |
| $\Delta = 2, \delta = 9/10$ | $(2, 15/4)$ | $0.175003$ | every even $L \ge 2$ cells |
| $\Delta = 5/2, \delta = 19/20$ | $(2, 17/4)$ | $0.324449$ | every even $L \ge 2$ cells |
| $\Delta = 3, \delta = 19/20$ | $(2, 19/4)$ | $0.142949$ | every even $L \ge 2$ cells |

## Model

The periodic dimerized spin-1 XXZ chain of $L$ two-spin cells ($N = 2L$ spin-1 sites, cell
Hilbert space dimension $d = 9$, coupling anisotropy $\Delta \ge 0$, dimerization $\delta \in (0, 1)$)
has Hamiltonian

```math
H_L(\Delta, \delta) = \sum_{j=1}^{L} \Big[
  (1 - \delta)\big(S_{2j-1}^x S_{2j}^x + S_{2j-1}^y S_{2j}^y + \Delta\, S_{2j-1}^z S_{2j}^z\big)
  + (1 + \delta)\big(S_{2j}^x S_{2j+1}^x + S_{2j}^y S_{2j+1}^y + \Delta\, S_{2j}^z S_{2j+1}^z\big)
\Big],
```

with periodic boundary conditions $S_{2L+1}^\alpha = S_1^\alpha$. Lengths $L$ count two-spin
cells (weak pairs $(2j-1, 2j)$), so the strong bond $(1 + \delta)$ acts between neighboring
cells and the weak bond $(1 - \delta)$ acts on-site.

## Reflection positivity

In the physical Cartesian spin-1 basis (`SpinOne.G`), the real antisymmetric generators
$G_\alpha = i S^\alpha$ ($\alpha \in \{x, y, z\}$) satisfy $-S_1^\alpha S_2^\alpha = G_\alpha \otimes G_\alpha$.
With internal cell reflection $F = \mathrm{SWAP}$ (swapping the two spins of a cell),

```math
-h_{\mathrm{bond}} = (1 + \delta)\Big[(1 \otimes G_x) \otimes F(1 \otimes G_x)F
  + (1 \otimes G_y) \otimes F(1 \otimes G_y)F
  + \Delta\,(1 \otimes G_z) \otimes F(1 \otimes G_z)F\Big],
```

and $o = -(1 - \delta)(G_x \otimes G_x + G_y \otimes G_y + \Delta\, G_z \otimes G_z)$ is real
symmetric and satisfies $F o F = o$, with no basis change. This physical-basis `RPRing` is
formalized in `code/leaderboard/Leaderboard/Models/SpinOneDimerizedXXZ.lean` (`model`, `oc_eq`,
`bond_eq`).

For Julia block diagonalization in the computational $S^z$ basis, rotating the second spin of
every cell by $V = \exp(-i \pi S^y)$ (`cell_unitary() = 1 ⊗ V`) preserves exact rational entries
and maps the bond to $-h = \sum_\alpha w_\alpha (1 \otimes C_\alpha) \otimes \mathrm{SWAP}(1 \otimes C_\alpha)\mathrm{SWAP}$
with $C_\alpha \in \{\sqrt{2} S^x, \sqrt{2} i S^y, S^z\}$ and weights
$((1 + \delta)/2, (1 + \delta)/2, (1 + \delta)\Delta)$ (omitting the $S^z$ factor at $\Delta = 0$).
Both the exact frame equivalence (`is_frame_change`) and the exact rational RP identity
(`verify_rp`) are verified over `Rational{BigInt}` in `src/SpinOneDimerizedXXZ.jl`, `check.jl`,
and `test/runtests.jl`.

## Seeds and certified bounds

All 12 points use even cell seed $n_0 = 2$ (complete verified spectra of the 2- and 4-cell
rings, $4$ and $8$ spins):

| $\Delta$ | $\delta$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound $\ge$ | chain bound $>$ | Lean 4 bound $>$ | $\Delta_{4\text{-cell}}$ (ED) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| $0$ | $19/20$ | $31/4$ | 0.049147276770299 | 0.031897253920609 | $0.240169$ | $0.239965$ | $0.240162$ | $0.7356$ |
| $0$ | $9/10$ | $15/2$ | 0.176772647082532 | 0.052825090887946 | $0.035415$ | $0.035388$ | $0.035407$ | $0.6447$ |
| $1/2$ | $19/20$ | $5$ | 0.019407568667863 | 0.020245884264569 | $0.530733$ | $0.530099$ | $0.530721$ | $1.2676$ |
| $1/2$ | $9/10$ | $9/2$ | 0.070537265699615 | 0.048082351547563 | $0.314580$ | $0.314228$ | $0.314567$ | $1.1625$ |
| $1/2$ | $17/20$ | $19/4$ | 0.162077555931514 | 0.046257102583809 | $0.104413$ | $0.104330$ | $0.104402$ | $1.0575$ |
| $3/2$ | $19/20$ | $15/4$ | 0.019574658350642 | 0.017136265414345 | $0.728680$ | $0.727835$ | $0.728665$ | $1.5482$ |
| $3/2$ | $9/10$ | $13/4$ | 0.068955519308688 | 0.049002495214809 | $0.438416$ | $0.437929$ | $0.438399$ | $1.3935$ |
| $3/2$ | $17/20$ | $13/4$ | 0.15137596826134 | 0.063657272807961 | $0.149968$ | $0.149846$ | $0.149951$ | $1.2379$ |
| $2$ | $19/20$ | $4$ | 0.039074552095406 | 0.028313683943039 | $0.518404$ | $0.518008$ | $0.518390$ | $1.2691$ |
| $2$ | $9/10$ | $15/4$ | 0.140249197944957 | 0.055819281882327 | $0.175003$ | $0.174792$ | $0.174988$ | $1.0733$ |
| $5/2$ | $19/20$ | $17/4$ | 0.075309818472037 | 0.046206594763387 | $0.324449$ | $0.324076$ | $0.324436$ | $1.0347$ |
| $3$ | $19/20$ | $19/4$ | 0.136814028412546 | 0.057455299866079 | $0.142949$ | $0.142783$ | $0.142938$ | $0.8360$ |

The generator uses rational defect caps that enclose both the original and independent spectral runs. The caps preserve the stated Lean seed assumptions and every displayed interval bound.

## Reproduce

Run from the repository root with Julia 1.12 (`--project=code/julia`) and `OPENBLAS_NUM_THREADS=1`:

- Generate all 12 certificates and `results/summary.json` (measured: 3 min 55.5 s, 1.75 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/certify.jl
  ```
- Fast certificate verification (measured: 6 min 20.7 s, 2.49 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/check.jl
  ```
- Full spectral replay (measured: 6 min 34.9 s, 2.52 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/check.jl --full
  ```
- Unit tests (29 assertions; measured: 3 min 51.4 s, 1.85 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_xxz/test/runtests.jl
  ```

## What is rigorous

- **Exact rational arithmetic (`Rational{BigInt}`):** The local bond and on-site matrices, the
  single-cell unitary frame change `is_frame_change(physical, model, 1 ⊗ V)`, the exact
  reflected reflection-positivity identity `verify_rp`, the doubling chain (`Recurrence.rational_gap_chain`),
  and the Lean 4 `ChainCertificate.Valid` proofs (`decide +kernel`).
- **Verified spectral enclosures (`CertifiedGaps.VerifiedSpectra`):** Complete spectra of every
  symmetry block of the 2- and 4-cell rings are enclosed under the IEEE binary64 rounding model
  (round-to-nearest, gradual underflow, standard $\gamma_n$ dot-product bound valid for any
  summation order and FMA) with BLAS residual and orthogonality norms, Weyl/Ostrowski
  perturbation bounds, and `IntervalArithmetic` $\log Z$ and doubling-recurrence bounds.
- **Lean 4 formalization:** `Leaderboard.Models.SpinOneDimerizedXXZ` proves the physical
  Cartesian-basis `RPRing` structure (`oc_eq`, `bond_eq`), and
  `Leaderboard.Records.SpinOneDimerizedXXZ` proves 12 `Record.Seeded` theorems using only the
  standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Floating-point diagnostic only:** `scripts/scan.jl` and the `numerical_gap` column
  ($\Delta_{4\text{-cell}}$) are unverified floating-point diagnostics.

## Layout

- `IDEAS.md`: Route analysis memo written before computation.
- `README.md`: Model summary, certified bounds, and reproduction instructions.
- `src/SpinOneDimerizedXXZ.jl`: Model definition, frame unitary, RP certificate, and point drivers
  (hash-pinned in `results/certificate_*.json`).
- `certify.jl`: Generates all 12 certificates and `results/summary.json` (hash-pinned).
- `check.jl`: Verifies stored certificates and `results/summary.json`, with `--full` spectral
  replay (hash-pinned).
- `scripts/scan.jl`: Floating-point seed scan across $(\Delta, \delta)$ at $n_0 = 2$ cells.
- `test/runtests.jl`: Unit tests for frame equivalence, RP identity, physical vs rotated spectra,
  isolated-dimer exact limit, and stored certificate spot check.
- `results/` (`../../../data/models/spin1_dimerized_xxz/`): 12 `certificate_D*_d*_n2.json` files
  and `summary.json`.
