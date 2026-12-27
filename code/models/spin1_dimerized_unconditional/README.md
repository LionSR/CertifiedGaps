# Dimerized spin-1 Heisenberg ring (unconditional Lean 4 proof)

**Unconditionally proved in Lean 4 at $\delta = 9/10$:** every even ring of $L \ge 2$ two-spin
cells ($N = 2L \ge 4$ spin-1 sites) has a unique ground state and spectral gap
$\Delta_L > \log(2.118823) / (29/8) \ge 0.207133998849$ (interval bound $0.207149448$).
This is the first unconditional Lean 4 spectral gap theorem (`Record.Unconditional`,
`tier: lean-unconditional`) for a spin-1 quantum chain: both the finite seed purity bounds at
$(n_0, \beta_0) = (2, 29/8)$ and the 14-step doubling chain are checked inside the Lean 4 kernel
with `decide +kernel`, zero `sorry`, and only the standard axioms (`propext`, `Classical.choice`,
`Quot.sound`). The route analysis is in [`IDEAS.md`](IDEAS.md).

| parameter | seed $(n_0\text{ cells}, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $\delta = 9/10$ | $(2, 29/8)$, one-sided kernel seed | $0.207133998849$ (Lean unconditional) | every even $L \ge 2$ cells ($N = 2L$ spins) |

## Model

```math
H_L = \sum_{j=1}^{2L} \left[1 + (-1)^j \delta\right] \mathbf{S}_j \cdot \mathbf{S}_{j+1}, \qquad
\mathbf{S}_j^2 = 2I,
```

on a periodic ring of $N = 2L$ spin-1 sites, represented in `CertifiedGaps.SpinOneDimerized.model`
as a ring of $L$ two-spin cells $(a, b) = (2x - 1, 2x)$ with weak intra-cell bond $1 - \delta$
(on-site term $o$, cell dimension $9$) and strong inter-cell bond $1 + \delta$ (bond term $h$).
Lengths $L$ and $n_0$ count two-spin cells.

**Stoquastic integer frame.** Conjugating each cell by the sitewise unitary
$V = U_0 \otimes U_1$, where $U_0 = \mathrm{szBasis}$ maps the Cartesian spin-1 basis to the
$S^z$ basis ($m \in \{-1, 0, +1\}$) and $U_1 = \mathrm{diag}(-1, 1, -1)\,\mathrm{szBasis}$
combines the $\pi$-rotation about $y$ with $U_0$, transforms both the weak and strong bonds into
the exact same integer matrix

```math
\mathrm{stoqExchangeZ} = -S^z \otimes S^z - \frac{1}{2}(S^+ \otimes S^+ + S^- \otimes S^-) \in \{-1, 0, +1\}^{9 \times 9},
```

whose off-diagonal entries are all in $\{-1, 0\}$. At $\delta = 9/10$ ($w_0 = 1$, $w_1 = 19$,
$q = 10$), the shifted operator

```math
P_L = 20 L I - 10 H_{\mathrm{stoq}}(L) \in \mathbb{N}^{3^{2L} \times 3^{2L}}
```

has strictly nonnegative integer entries and exact row-sum bound $p_0(L) = 60 L$. Both the
unitary equivalence and the identity $P_L = 20 L I - 10 H_{\mathrm{stoq}}(L)$ are proved in Lean 4
(`Leaderboard.Unconditional.SpinOneDimerized`) and checked in exact rational/algebraic arithmetic
in Julia (`verify_rotated_sz_equivalence`).

## Reflection positivity

In the Cartesian frame (`CertifiedGaps.SpinOneDimerized.model`), with $G_\alpha = i S^\alpha$
real antisymmetric and $F$ the two-spin cell swap ($F^2 = I$, $F o F = o$), the inter-cell bond
factors as

```math
-h = (1 + \delta) \sum_{\alpha \in \{x, y, z\}} C_\alpha \otimes F C_\alpha F, \qquad
C_\alpha = I_3 \otimes G_\alpha.
```

This is proved in `code/lean/CertifiedGaps/Models/SpinOneDimerized.lean` (so `RPRing` gives the
spatial moment inequalities for all even $L \ge 2$) and independently verified by exact rational
arithmetic in `Spin1DimerizedUnconditional.verify_cartesian_rp`.

## Seeds and certified bounds

Reflection positivity implies $P_{\mathrm{s}}(2, \beta_0) \le 1$, so the one-sided reduction
(`purities_of_oneSided`) certifies both seed purities at $(n_0, \beta_0) = (2, 29/8)$ from:

1. **Trace upper bound on $L = 2$ cells ($81$ states):** repeated packed-row squaring ($k = 6$
   squarings, degree-4 Taylor polynomial $T_4$ in $P_2$, upward bit-shift rounding) proves
   $`Z_2(\beta_0) \le e^{8\beta_0} T`$ with $T = 124370543 / 500000000$.
2. **Integer Rayleigh quotient on $L = 4$ cells ($6{,}561$ states):** a single 16-bit integer
   trial vector in the staggered $S^z = 0$ sector (1,001 nonzero entries) proves
   $`E_0(4) < (80 - \kappa_1 / \kappa_2) / 10`$ with $\kappa_1 = 23861046188$ and
   $\kappa_2 = 10^8$, hence $`Z_4(\beta_0) \ge e^{-\beta_0 E}`$ and
   $`Z_4(2\beta_0) \ge e^{-2\beta_0 E}`$.

Together with the rational exponential lower bound $\mathrm{expLow}_{32}(z) \le e^{-z}$, this
proves inside Lean 4 (`Leaderboard.Unconditional.SpinOneDimerized.seedBounds_d9_10`):

| $\delta$ | seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}} \ge 1 - P_{\mathrm{s}}(2, 29/8)$ | $\varepsilon_\tau \ge 1 - P_\tau(4, 29/8)$ | Lean unconditional bound | Julia interval bound |
|---|---|---|---:|---:|---:|
| $9/10$ | $(2, 29/8)$ | `6357393//10^8` | `12310622//10^8` (`1231062154243551//10^16` in JSON) | $0.207133998849$ ($\log(2.118823)/(29/8)$) | $0.207149448$ |

The Lean record `Leaderboard.Records.SpinOneDimerized.delta_9_10_unconditional` combines
`seedBounds_d9_10` with the 14-step kernel-checked chain
`Leaderboard.Chains.SpinOneDimerized.delta_9_10_unconditional_valid` to prove
`Record.Unconditional (SpinOneDimerized.model (9 / 10)).spectrum 2 r (29 / 8)`.

## Reproduce

From the repository root, with Julia 1.12 (`OPENBLAS_NUM_THREADS=1`) and Lean 4 (`lake`):

```sh
# Julia certificate generation, replay, and unit tests
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_unconditional/certify.jl
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_unconditional/check.jl
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_unconditional/check.jl --full
OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/spin1_dimerized_unconditional/test/runtests.jl

# Lean 4 unconditional proof build, audit, and independent kernel replay
lake build Leaderboard.Unconditional.SpinOneDimerizedData
lake build Leaderboard.Unconditional.SpinOneDimerized
lake build Leaderboard leaderboard_audit
lake exe leaderboard_audit home_page/_data/lean_records.json
LEAN_NUM_THREADS=1 lake env leanchecker Leaderboard.Unconditional.SpinOneDimerizedData
LEAN_NUM_THREADS=1 lake env leanchecker Leaderboard.Unconditional.SpinOneDimerized
LEAN_NUM_THREADS=1 lake env leanchecker Leaderboard.Chains.SpinOneDimerized
LEAN_NUM_THREADS=1 lake env leanchecker Leaderboard.Records.SpinOneDimerized
```

Measured on a shared 2-core aarch64 Linux machine (`OPENBLAS_NUM_THREADS=1`, including Julia
startup): `check.jl` 17.9 s (14.7 s driver), `check.jl --full` 17.6 s (14.5 s driver),
`test/runtests.jl` 22.3 s (9/9 assertions), `lake build Leaderboard.Unconditional.SpinOneDimerizedData`
110 s (1.90 GB peak RSS), `lake build Leaderboard.Unconditional.SpinOneDimerized` 170 s (2.11 GB
peak RSS), and `LEAN_NUM_THREADS=1 lake env leanchecker` on the four modules 112.7 s, 139.4 s,
39.0 s, and 68.3 s (peak RSS $\le 2.21\text{ GB}$).

## What is rigorous

- **Unconditional Lean 4 theorem (`Leaderboard.Records.SpinOneDimerized.delta_9_10_unconditional`):**
  every step from the Hamiltonian `CertifiedGaps.SpinOneDimerized.model (9 / 10)` through the
  rotated-$S^z$ unitary equivalence, the 81-state trace upper bound (`traceCheck_d9_10`), the
  6,561-state Rayleigh quotient (`rayleighCheck_d9_10`), the one-sided purity bounds, and the
  14-step doubling chain is proved in Lean 4 and checked inside the Lean kernel (`decide +kernel`,
  independently replayed by `leanchecker`), using only `propext`, `Classical.choice`, and
  `Quot.sound`. No floating-point or external numerical assumptions enter the Lean proof.
- **Companion Julia certificate (`results/certificate_d9_10.json`):** exact rational and
  arbitrary-precision integer arithmetic (`BigInt`, `Rational{BigInt}`) for RP, basis equivalence,
  `traceCheck`, `rayleighCheck`, `expLow`, seed defects, and the exact rational doubling chain;
  `IntervalArithmetic` for the 48-step `certified_gap_bound`. `verify_model_metadata` enforces
  model-local source hashes (`src/`, `certify.jl`, `check.jl`).
- **Floating-point only:** `compute_trial_vector()` in `certify.jl` uses KrylovKit `eigsolve` to
  propose a candidate integer trial vector on the 6,561-state ring; the certificate and Lean proof
  verify only the resulting quantized integer vector by exact integer arithmetic, so any
  approximation in `eigsolve` affects sharpness, never rigor. The `L = 2` eigensolve inside
  `check.jl --full` is a sanity cross-check only.

## Layout

Stored results live in
[`data/models/spin1_dimerized_unconditional/`](../../../data/models/spin1_dimerized_unconditional/);
this directory's `results/` is a relative symlink to that canonical location.

- `IDEAS.md`: route analysis memo and outcome summary.
- `README.md`: this overview.
- `src/Spin1DimerizedUnconditional.jl`: exact RP and rotated-$S^z$ checks, packed-row `traceCheck`
  and sparse `rayleighCheck` implementations, Lean data writer, and certificate generator/checker.
- `certify.jl`: regenerates `results/certificate_d9_10.json` and
  `code/leaderboard/Leaderboard/Unconditional/SpinOneDimerizedData.lean`.
- `check.jl`: standalone exact checker (`--full` also verifies the generated Lean witness file and
  cross-checks the 4-spin trace against exact diagonalization).
- `test/runtests.jl`: unit and regression tests.
- `results/certificate_d9_10.json`: stored exact one-sided certificate.
- No `Project.toml` or `Manifest.toml`: runs in the shared core environment (`--project=code/julia`).
