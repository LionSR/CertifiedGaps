# 3-state quantum Potts chain in transverse and longitudinal fields

This directory certifies uniform spectral gap lower bounds for the periodic 3-state quantum
Potts chain in transverse field $g$ and longitudinal symmetry-breaking field $h$ across a 2D
grid of 19 parameter points ($g \in \{1/2, 3/4, 1, 3/2, 2\}$, $h \in \{1, 1/2, 1/4, 1/8\}$),
spanning the ordered ferromagnetic confined phase ($g < 1$), the self-dual $c = 4/5$ critical
point ($g = 1$), and the paramagnetic phase ($g > 1$). All 19 points use complete verified
spectra of the 4- and 8-site rings and cover **every even ring length $L \ge 4$ sites**. Every
point also carries a companion physical-basis Lean 4 theorem in
`Leaderboard.Records.Potts3Longitudinal`.

| parameter | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $g = 1/2, h = 1$ | $(4, 17/8)$ | $6.533600$ | every even $L \ge 4$ |
| $g = 1/2, h = 1/2$ | $(4, 9/4)$ | $4.625684$ | every even $L \ge 4$ |
| $g = 1/2, h = 1/4$ | $(4, 27/8)$ | $2.226647$ | every even $L \ge 4$ |
| $g = 1/2, h = 1/8$ | $(4, 11/2)$ | $1.022826$ | every even $L \ge 4$ |
| $g = 3/4, h = 1$ | $(4, 7/4)$ | $5.967461$ | every even $L \ge 4$ |
| $g = 3/4, h = 1/2$ | $(4, 15/8)$ | $3.895312$ | every even $L \ge 4$ |
| $g = 3/4, h = 1/4$ | $(4, 5/2)$ | $1.802665$ | every even $L \ge 4$ |
| $g = 3/4, h = 1/8$ | $(4, 31/8)$ | $0.707073$ | every even $L \ge 4$ |
| $g = 1, h = 1$ | $(4, 3/2)$ | $5.309756$ | every even $L \ge 4$ |
| $g = 1, h = 1/2$ | $(4, 13/8)$ | $3.080719$ | every even $L \ge 4$ |
| $g = 1, h = 1/4$ | $(4, 17/8)$ | $1.230621$ | every even $L \ge 4$ |
| $g = 1, h = 1/8$ | $(4, 27/8)$ | $0.204500$ | every even $L \ge 4$ |
| $g = 3/2, h = 1$ | $(4, 5/4)$ | $4.116892$ | every even $L \ge 4$ |
| $g = 3/2, h = 1/2$ | $(4, 11/8)$ | $1.732461$ | every even $L \ge 4$ |
| $g = 3/2, h = 1/4$ | $(4, 15/8)$ | $0.281963$ | every even $L \ge 4$ |
| $g = 2, h = 1$ | $(4, 9/8)$ | $3.320881$ | every even $L \ge 4$ |
| $g = 2, h = 1/2$ | $(4, 5/4)$ | $1.438817$ | every even $L \ge 4$ |
| $g = 2, h = 1/4$ | $(4, 11/8)$ | $0.867995$ | every even $L \ge 4$ |
| $g = 2, h = 1/8$ | $(4, 11/8)$ | $0.783774$ | every even $L \ge 4$ |

## Model

The periodic 3-state quantum Potts chain of $L$ sites (local Hilbert space dimension $d = 3$,
basis $|0\rangle, |1\rangle, |2\rangle$) in transverse field $g \ge 0$ and longitudinal field
$h > 0$ has Hamiltonian

```math
H_L(g, h) = -\sum_{j=1}^L \big(Z_j Z_{j+1}^\dagger + Z_j^\dagger Z_{j+1}\big)
  - g \sum_{j=1}^L \big(X_j + X_j^\dagger\big)
  - h \sum_{j=1}^L \big(Z_j + Z_j^\dagger\big),
```

where $Z = \mathrm{diag}(1, \omega, \omega^2)$ ($\omega = e^{2\pi i / 3}$) and
$X |a\rangle = |(a + 1) \bmod 3\rangle$, with periodic boundary conditions $Z_{L+1} = Z_1$.
Lengths $L$ count individual sites.

## Reflection positivity

In the physical computational basis with trivial internal reflection $F = I_3$, every term is
real symmetric with rational entries and exact reflection positivity holds with no basis change:

```math
-h_{\mathrm{bond}} = 3\,\delta_{\sigma_j, \sigma_{j+1}} - 1
  = 2 C_1 \otimes C_1 + 6 C_2 \otimes C_2,
\qquad C_1 = \mathrm{diag}(1, -1/2, -1/2),\quad C_2 = \mathrm{diag}(0, 1/2, -1/2),
```

and $o = -g(X + X^\dagger) - h(Z + Z^\dagger) = -g(J_3 - I_3) - h\,\mathrm{diag}(2, -1, -1)$
is real symmetric. The exact rational identity is verified over `Rational{BigInt}` via
`verify_rp` in `src/Potts3Longitudinal.jl`, `check.jl`, and `test/runtests.jl`, and formalized
in `code/leaderboard/Leaderboard/Models/Potts3Longitudinal.lean` (`model`, `bond_eq`, `oc_eq`).

## Seeds and certified bounds

All 19 points use even seed length $n_0 = 4$ (complete verified spectra of the 4- and 8-site
rings):

| $g$ | $h$ | $\beta_0$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | interval bound $\ge$ | chain bound $>$ | Lean 4 bound $>$ | $\Delta_8$ (ED) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| $1/2$ | $1$ | $17/8$ | 2.15142043e-07 | 3.33327082e-07 | $6.533600$ | $6.527637$ | $6.533573$ | $8.3221$ |
| $1/2$ | $1/2$ | $9/4$ | 1.262839553e-05 | 4.295985259e-06 | $4.625684$ | $4.620053$ | $4.625659$ | $6.5479$ |
| $1/2$ | $1/4$ | $27/8$ | 0.000272268178327 | 1.26333439e-07 | $2.226647$ | $2.224770$ | $2.226630$ | $5.4486$ |
| $1/2$ | $1/8$ | $11/2$ | 0.001797181757227 | 4.94225183e-07 | $1.022826$ | $1.021674$ | $1.022816$ | $2.9213$ |
| $3/4$ | $1$ | $7/4$ | 5.338371101e-06 | 1.1403811319e-05 | $5.967461$ | $5.960221$ | $5.967429$ | $7.8608$ |
| $3/4$ | $1/2$ | $15/8$ | 0.000252473410566 | 0.00013686323334 | $3.895312$ | $3.891933$ | $3.895282$ | $5.8346$ |
| $3/4$ | $1/4$ | $5/2$ | 0.005436578833683 | 7.0543127402e-05 | $1.802665$ | $1.801398$ | $1.802642$ | $4.4899$ |
| $3/4$ | $1/8$ | $31/8$ | 0.030705393641271 | 8.9919188882e-05 | $0.707073$ | $0.706255$ | $0.707058$ | $2.7592$ |
| $1$ | $1$ | $3/2$ | 5.392974699e-05 | 0.000141828982056 | $5.309756$ | $5.305532$ | $5.309719$ | $7.3535$ |
| $1$ | $1/2$ | $13/8$ | 0.002317017939376 | 0.001591211673775 | $3.080719$ | $3.076820$ | $3.080684$ | $5.0745$ |
| $1$ | $1/4$ | $17/8$ | 0.033346779567978 | 0.00245381906622 | $1.230621$ | $1.229130$ | $1.230595$ | $3.4811$ |
| $1$ | $1/8$ | $27/8$ | 0.167946845407935 | 0.002206619565853 | $0.204500$ | $0.204266$ | $0.204484$ | $2.1158$ |
| $3/2$ | $1$ | $5/4$ | 0.001209583411256 | 0.002165661239578 | $4.116892$ | $4.111824$ | $4.116847$ | $6.3749$ |
| $3/2$ | $1/2$ | $11/8$ | 0.028892837583046 | 0.021956664738958 | $1.732461$ | $1.730158$ | $1.732421$ | $3.8176$ |
| $3/2$ | $1/4$ | $15/8$ | 0.164289887292915 | 0.037653018415826 | $0.281963$ | $0.281752$ | $0.281933$ | $2.2776$ |
| $2$ | $1$ | $9/8$ | 0.006351416385277 | 0.00753766882216 | $3.320881$ | $3.318065$ | $3.320831$ | $5.7748$ |
| $2$ | $1/2$ | $5/4$ | 0.050837614368117 | 0.035061255362639 | $1.438817$ | $1.437550$ | $1.438772$ | $3.7164$ |
| $2$ | $1/4$ | $11/8$ | 0.095036594106039 | 0.042623854220413 | $0.867995$ | $0.866843$ | $0.867954$ | $3.2087$ |
| $2$ | $1/8$ | $11/8$ | 0.103904045337177 | 0.046022275493897 | $0.783774$ | $0.783198$ | $0.783733$ | $3.2843$ |

## Reproduce

Run from the repository root with Julia 1.12 (`--project=code/julia`) and `OPENBLAS_NUM_THREADS=1`:

- Generate all 19 certificates and `results/summary.json` (measured: 1 min 40.9 s, 1.24 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3_longitudinal/certify.jl
  ```
- Fast certificate verification (measured: 23.1 s, 1.07 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3_longitudinal/check.jl
  ```
- Full spectral replay (measured: 1 min 13.8 s, 1.20 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3_longitudinal/check.jl --full
  ```
- Unit tests (27 assertions; measured: 27.8 s, 1.03 GB max RSS):
  ```sh
  OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3_longitudinal/test/runtests.jl
  ```

## What is rigorous

- **Exact rational arithmetic (`Rational{BigInt}`):** The local bond and on-site matrices in the
  physical basis, the exact reflection-positivity identity `verify_rp`, the doubling chain
  (`Recurrence.rational_gap_chain`), and the Lean 4 `ChainCertificate.Valid` proofs
  (`decide +kernel`).
- **Verified spectral enclosures (`CertifiedGaps.VerifiedSpectra`):** Complete spectra of every
  momentum and reflection symmetry block of the 4- and 8-site rings are enclosed under the IEEE
  binary64 rounding model (round-to-nearest, gradual underflow, standard $\gamma_n$ dot-product
  bound valid for any summation order and FMA) with BLAS residual and orthogonality norms,
  Weyl/Ostrowski perturbation bounds, and `IntervalArithmetic` $\log Z$ and doubling-recurrence
  bounds.
- **Lean 4 formalization:** `Leaderboard.Models.Potts3Longitudinal` proves the physical-basis
  `RPRing` structure (`bond_eq`, `oc_eq`), and `Leaderboard.Records.Potts3Longitudinal` proves
  19 `Record.Seeded` theorems using only the standard axioms (`propext`, `Classical.choice`,
  `Quot.sound`).
- **Floating-point diagnostic only:** `scripts/scan.jl` and the `numerical_gap` column
  ($\Delta_8$) are unverified floating-point diagnostics.

## Layout

- `IDEAS.md`: Route analysis memo written before computation.
- `README.md`: Model summary, certified bounds, and reproduction instructions.
- `src/Potts3Longitudinal.jl`: Model definition, exact RP certificate, and point drivers
  (hash-pinned in `results/certificate_*.json`).
- `certify.jl`: Generates all 19 certificates and `results/summary.json` (hash-pinned).
- `check.jl`: Verifies stored certificates and `results/summary.json`, with `--full` spectral
  replay (hash-pinned).
- `scripts/scan.jl`: Floating-point seed scan across $(g, h)$ at $n_0 = 4$.
- `test/runtests.jl`: Unit tests for exact bond matrix, RP identity, classical $g = 0$ exact
  spectrum, $h = 0$ degeneracy check, and stored certificate spot check.
- `results/` (`../../../data/models/potts3_longitudinal/`): 19 `certificate_g*_h*_n4.json` files
  and `summary.json`.
