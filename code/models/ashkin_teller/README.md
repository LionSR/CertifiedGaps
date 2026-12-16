# Quantum Ashkin–Teller chain

This module certifies uniform spectral gaps for the quantum Ashkin–Teller chain (including the
4-state quantum Potts chain at $\lambda = 1$) across ten parameter points on the
$`(\lambda, g)`$ grid above the Kramers–Wannier self-dual critical line $g_c(\lambda) = 1$, each
with a unique ground state, for every even ring length $L \ge 2$ sites. The certificates are
produced by the shared core (`CertifiedGaps.GapCertificates.certify_point`) from complete
verified spectra at seed length $n_0 = 4$ ($L = 4$ and $L = 8$ two-qubit sites), together with
the verified gap of the $L = 2$ ring (`finite_bridge`). Method and scans: [`METHOD.md`](METHOD.md);
route analysis: [`IDEAS.md`](IDEAS.md).

| $(\lambda, g)$ | seed $(n_0, \beta_0)$ | certified gap $\ge$ | lengths covered |
|---|---|---:|---|
| $(1, 3)$ (4-state Potts) | $(4, 3/4)$ | 4.259981963 | every even $L \ge 2$ |
| $(1, 5/2)$ (4-state Potts) | $(4, 7/8)$ | 2.836848426 | every even $L \ge 2$ |
| $(1, 2)$ (4-state Potts) | $(4, 17/16)$ | 1.357142566 | every even $L \ge 2$ |
| $(1, 7/4)$ (4-state Potts) | $(4, 21/16)$ | 0.536318692 | every even $L \ge 2$ |
| $(1/2, 3)$ | $(4, 15/16)$ | 2.974781161 | every even $L \ge 2$ |
| $(1/2, 5/2)$ | $(4, 35/32)$ | 1.896800607 | every even $L \ge 2$ |
| $(1/2, 2)$ | $(4, 11/8)$ | 0.772742322 | every even $L \ge 2$ |
| $(1/4, 3)$ | $(4, 35/32)$ | 2.123547478 | every even $L \ge 2$ |
| $(1/4, 5/2)$ | $(4, 41/32)$ | 1.248983061 | every even $L \ge 2$ |
| $(1/4, 2)$ | $(4, 27/16)$ | 0.294335848 | every even $L \ge 2$ |

## Model

Each unit cell is a single two-qubit site ($d = 4$, two spin-1/2 degrees of freedom $a, b$). On
a periodic ring of $L$ sites (lengths $L$ count two-qubit sites; $N = 2L$ spins; the $L = 2$
ring retains both periodic bonds per the core convention),

```math
H_L = -\sum_{j=1}^L \bigl(Z_{j,a} Z_{j+1,a} + Z_{j,b} Z_{j+1,b}
      + \lambda\, Z_{j,a} Z_{j,b} Z_{j+1,a} Z_{j+1,b}\bigr)
      - g \sum_{j=1}^L \bigl(X_{j,a} + X_{j,b} + \lambda\, X_{j,a} X_{j,b}\bigr),
```

with $\lambda > 0$ and $g > 0$. For $0 \le \lambda \le 1$, the chain is Kramers–Wannier self-dual
with a continuous critical line at $g_c(\lambda) = 1$ (central charge $c = 1$ with continuously
varying critical exponents). At $\lambda = 1$, it is the **4-state quantum Potts chain** ($S_4$
permutation symmetry), since
$Z_a Z_{a'} + Z_b Z_{b'} + Z_a Z_b Z_{a'} Z_{b'} = 4\delta_{\sigma,\sigma'} - 1$
and $X_a + X_b + X_a X_b = 4 P_+ - I$. For $g > 1$ and $0 \le \lambda \le 1$, the chain lies in
the gapped paramagnetic phase with a unique ground state.

The certificates work in the **Hadamard-rotated frame** obtained by applying the exact rational
orthogonal involution $W = (H \otimes H)/2$ (with
$`H = \begin{pmatrix}1 & 1\\ 1 & -1\end{pmatrix}`$, `AshkinTeller.site_hadamard`) to every site.
This maps $X \leftrightarrow Z$ on both qubits,
yielding `AshkinTeller.ashkin_teller(λ, g)` with bond
$`h = -(X_a X_{a'} + X_b X_{b'} + \lambda\, X_a X_b X_{a'} X_{b'})`$ and diagonal on-site term
$`o = -g(Z_a + Z_b + \lambda\, Z_a Z_b)`$. Both qubit parities $P_a = \prod_j Z_{j,a}$
(`charge = [0, 0, 1, 1]`, `modulus = 2`) and $P_b = \prod_j Z_{j,b}$ (`symmetries = [PARITY_B]`)
are conserved, and lattice reflection (`reflection = I`) makes every momentum block real
symmetric. `check.jl` and `test/runtests.jl` verify the frame change from the physical
Hamiltonian (`physical_ashkin_teller`) exactly over `Rational{BigInt}` via `is_frame_change`.

## Reflection positivity

In the rotated frame, the three real integer matrices $C_1 = X \otimes I$, $C_2 = I \otimes X$,
and $C_3 = X \otimes X$ with positive rational weights $`w = [1, 1, \lambda]`$ satisfy

```math
-h = C_1 \otimes C_1 + C_2 \otimes C_2 + \lambda\, C_3 \otimes C_3
```

identically over `Rational{BigInt}` ($F = I$, single-site cell), and $o$ is real diagonal.
`AshkinTeller.ashkin_teller_rp` passes these factors and weights to the core `rp_certificate`,
whose `verify_rp` checks the identity exactly over `Rational{BigInt}`; every certificate stores
them and `check.jl` re-verifies them. In the physical frame, the same identity holds with
$Z \otimes I$, $I \otimes Z$, $Z \otimes Z$ (`physical_ashkin_teller_rp`, also verified in the
tests).

## Seeds and certified bounds

Complete-spectrum seeds at $n_0 = 4$ sites ($L = 4$ and $L = 8$, `AshkinTeller.POINTS`,
certificates `results/certificate_lam<λ>_g<g>.json`). Both $Z_4(\beta_0)$ and
$Z_8(\beta_0), Z_8(2\beta_0)$ come from complete verified spectra of all symmetry blocks
(`VerifiedSpectra.verified_ring_spectrum`), giving direct uncoupled bounds on
$1 - P_{\mathrm{s}}(4, \beta_0)$ and $1 - P_\tau(8, \beta_0)$. Stored defects are padded upward
by $10^{-8}$ (`defect_padding`, a valid weakening to absorb platform-dependent LAPACK eigenpair
radii).

| $(\lambda, g)$ | seed $(n_0, \beta_0)$ | $\varepsilon_{\mathrm{s}}$ | $\varepsilon_\tau$ | certified gap $\ge$ (interval) | exact chain bound | $L = 2$ bridge $\ge$ | 8-site gap (ED) |
|---|---|---:|---:|---:|---:|---:|---:|
| $(1, 3)$ | $(4, 3/4)$ | 0.011577095626940 | 0.012005680379656 | 4.259981963 | $> 4.255758367$ | 9.3719027 | 9.5089 |
| $(1, 5/2)$ | $(4, 7/8)$ | 0.026325177101400 | 0.019979527364722 | 2.836848426 | $> 2.833228201$ | 7.3146736 | 7.4100 |
| $(1, 2)$ | $(4, 17/16)$ | 0.074237583136572 | 0.040398357348376 | 1.357142566 | $> 1.355651884$ | 5.2713490 | 5.2567 |
| $(1, 7/4)$ | $(4, 21/16)$ | 0.145989639179763 | 0.039492442309671 | 0.536318692 | $> 0.535715320$ | 4.2676896 | 4.1397 |
| $(1/2, 3)$ | $(4, 15/16)$ | 0.018590599746382 | 0.016197567042555 | 2.974781161 | $> 2.971402284$ | 6.8357998 | 6.7581 |
| $(1/2, 5/2)$ | $(4, 35/32)$ | 0.040195888381734 | 0.026878143020914 | 1.896800607 | $> 1.895352517$ | 5.3333220 | 5.2085 |
| $(1/2, 2)$ | $(4, 11/8)$ | 0.106477608747486 | 0.044469495059984 | 0.772742322 | $> 0.772166376$ | 3.8486880 | 3.6314 |
| $(1/4, 3)$ | $(4, 35/32)$ | 0.031041907280217 | 0.022604898365806 | 2.123547478 | $> 2.120651298$ | 5.5748663 | 5.3776 |
| $(1/4, 5/2)$ | $(4, 41/32)$ | 0.064071130310127 | 0.036773398067965 | 1.248983061 | $> 1.247746886$ | 4.3537221 | 4.1022 |
| $(1/4, 2)$ | $(4, 27/16)$ | 0.160279867184248 | 0.048996449946281 | 0.294335848 | $> 0.294101203$ | 3.1547253 | 2.8131 |

The headline is the outward-rounded interval bound `interval_bound_decimal` of
`certified_gap_bound(εₛ, εₜ, β₀)` (rounded down above); `gap_lower_bound` is the slightly
smaller exact rational doubling-chain bound. Both hold for every even $L \ge 4$. Each certificate
also stores `finite_bridge`, an outward bound on the gap of the $L = 2$ ring from its complete
verified spectrum; it exceeds the certified bound at every point, extending every claim to every
even $L \ge 2$. At $(1, 3/2)$ and $(1/2, 7/4)$, no admissible $n_0 = 4$ seed exists.

## Reproduce

From the repository root, with Julia 1.12 and `export OPENBLAS_NUM_THREADS=1`, in the shared core
environment:

```sh
julia --project=code/julia -e 'using Pkg; Pkg.instantiate()'
julia --project=code/julia code/models/ashkin_teller/certify.jl            # all 10 certificates
julia --project=code/julia code/models/ashkin_teller/certify.jl 1//1 2//1  # one point
julia --project=code/julia code/models/ashkin_teller/check.jl              # fast checker
julia --project=code/julia code/models/ashkin_teller/check.jl --full       # + fresh spectra
julia --project=code/julia code/models/ashkin_teller/test/runtests.jl      # unit tests
julia --project=code/julia code/models/ashkin_teller/scripts/scan.jl       # floating-point scan
```

Measured run times on a 2-core ARM Linux host (`OPENBLAS_NUM_THREADS=1`, Julia 1.12.7):

- `certify.jl` (all 10 points from scratch): 17 min 49 s wall (~100–120 s per point), peak RSS
  1.25 GB;
- `check.jl` (fast): 29.1 s wall (re-verifies frame change, RP, chains, interval bounds, and
  fresh $L = 2$ bridges);
- `check.jl --full`: 1,058 s CPU (2 h 53 m wall on a heavily loaded shared host), peak RSS
  1.34 GB (recomputes complete verified 4- and 8-site spectra for all 10 points and confirms
  fresh defects lie strictly below the stored padded values);
- `test/runtests.jl`: 69 assertions passed in 23.8 s wall;
- `scripts/scan.jl`: 7 min 56 s wall (12 grid points), peak RSS 0.98 GB.

## What is rigorous

- **Rigorous:** the exact Hadamard frame change `is_frame_change` and exact reflection-positivity
  identity $-h = C_1 \otimes C_1 + C_2 \otimes C_2 + \lambda C_3 \otimes C_3$ over
  `Rational{BigInt}`; complete verified spectra of the 2-, 4-, and 8-site rings via
  `CertifiedGaps.VerifiedSpectra` (exact splitting into $P_a \times P_b \times$ momentum blocks
  with lattice reflection making every block real symmetric, interval-enclosed block entries,
  `verified_eigen` with explicit a priori $\gamma_{N+8}$ binary64 rounding bounds, polar/Ostrowski
  and Weyl enclosures); interval-arithmetic $\log Z$ enclosures; outward-rounded seed defects
  padded by $10^{-8}$; exact rational doubling chain and interval `certified_gap_bound`; and
  verified $L = 2$ `finite_bridge` gap enclosures. Trusted base: IEEE binary64 round-to-nearest
  with gradual underflow, standard (non-fast-math) BLAS/LAPACK producing finite output,
  `IntervalArithmetic`, and the repository's two-purity theorem.
- **Fast vs. full verification:** `check.jl` checks pinned source hashes (`AshkinTeller.SOURCES`),
  exact Hadamard frame change, exact model/RP/seed/param equality, exact chain and interval bound,
  and fresh $L = 2$ bridges, trusting the stored seed defect enclosures as written by `certify.jl`.
  `check.jl --full` recomputes the complete verified 4- and 8-site spectra from scratch for every
  point and requires the fresh defects to be at most the stored padded ones.
- **Numerical only (not used in the proof):** `scripts/scan.jl`, the choice of $\beta_0$, the
  8-site ED reference gaps, the negative diagnostics at $(1, 3/2)$ and $(1/2, 7/4)$, and the
  literature critical line $g_c(\lambda) = 1$.

## Layout

Stored results live in [`data/models/ashkin_teller/`](../../../data/models/ashkin_teller/); this
directory's `results/` is a relative symlink to that canonical location.

- `src/AshkinTeller.jl`: physical and Hadamard-rotated models, frame change, exact RP
  certificates, `finite_bridge`, file names, and pinned `SOURCES`.
- `src/points.jl`: list of certified parameter points `POINTS` (unpinned so adding a point leaves
  existing certificates valid).
- `certify.jl`, `check.jl`: certificate generator and standalone checker (pinned in `SOURCES`).
- `scripts/scan.jl`: floating-point screening of complete $n_0 = 4$ seeds across $(\lambda, g)$.
- `test/runtests.jl`: exact frame change, 4-state Potts Kronecker-delta identity at $\lambda = 1$,
  exact RP, core verified blocks vs. independent full physical Hamiltonian at $L \in \{2, 4\}$,
  and $L = 2$ bridge tests.
- `results/certificate_lam<λ>_g<g>.json`: core-format gap certificates.
