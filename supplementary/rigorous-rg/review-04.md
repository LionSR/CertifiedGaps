# Review 04: biquadratic bound, string order, energy density, gap stability

Independent adversarial review of the pieces added to `code/rigorous-rg/` after `review-03.md`:

1. `scripts/biquadratic_moments_arb.jl` and `results/spin1_umps_D100_biquadratic_M*.json`;
2. `scripts/string_order_arb.jl`, `scripts/energy_density_arb.jl` and their outputs
   `results/spin1_umps_D100_string_order.json`, `results/spin1_umps_D64_energy_density.json`;
3. Lean: `GapStability.lean`, `SpinOneBiquadratic.lean`, `SpinOneBiquadraticD100.lean`,
   `SpinOneString.lean`, and the `SzInputs` / `string_order_N` part of `SpinOneTrialD100.lean`;
4. the claims in `code/rigorous-rg/README.md` and `supplementary/rigorous-rg/draft.md`.

State of the tree: branch `claude/rigorous-rg` at `a94a0ae`. I did not edit any script under
review, any result file, or anything under `code/lean/`, `data/`, `paper/`. My helper scripts are
`code/rigorous-rg/scripts/review/review04_bruteforce.jl`, `review04_arithmetic.jl` and
`review04_ed.jl`.

## Verdict

I found **no error in a theorem statement, in a proof, or in a stored enclosure**. I found
**two numbers in `draft.md` that are rounded in the wrong direction** (they claim slightly more
than is proved), one sentence in `draft.md` that credits earlier reviews with checks they did not
make, and a few smaller overstatements and stale sentences, listed in Section 5. The
bond-dimension-100 production runs at 64 to 1024 sites were **not** rerun; what supports them is
described in Section 1.3 and Section 6.

## 1. `biquadratic_moments_arb.jl`

### 1.1 Reading

- **Bond operator and basis.** The script includes `umps_moments_arb.jl`, stores the Heisenberg
  bond `X` returned by `bond_matrix()` in a constant, and then redefines `bond_matrix()` as
  `M·X − X·X`. `X` is the 9×9 integer matrix of `S·S` in the basis index `3(s+1) + (t+1) + 1`,
  first site most significant, which is the word order (`word_index`) used for the tensor
  insertions, with `A[s+2]` the matrix of `S^z = s`. `X·X` is the matrix square in that same
  basis, so the new bond is `M X − X²` in the basis of the tensor. Every operator in the included
  file is built by calling `bond_matrix()` at run time (`shifted_operators`), after the
  redefinition, so the whole computation switches to the new bond. The method overwrite inside
  one module is fragile style (it depends on the order of definitions), but it does what is
  claimed; the brute-force test below would have caught a failure.
- **Variance formula.** The formula of `umps_moments_arb.jl` (same-bond term, the two overlapping
  terms symmetrized, `N(N−3)` ordered disjoint pairs through `S_{N−4}`) uses only that the bond
  term is a two-site operator. The reduction to charge sectors `c ≥ 0` needs the bond matrix to
  be real symmetric and `S^z` conserving; `M X − X²` is both, and `shifted_operators` checks the
  symmetry at run time.
- **Scaling.** The balls are for `M·H^λ`. Energies are divided by `M` and variances by `M²` as
  exact rationals (`elo / M` with `M::BigInt`) before `dec_floor` / `dec_ceil`, so the rounding is
  outward: `e_lo` down, `e_hi` up, `V` up, `variance_lower` down.
- **Shift.** The energy shift per bond is `M·(−1.401484) − 2.44`, about `0.07` away from the
  actual value `M·(−1.401484) − 2.37`. This only costs a few bits of cancellation and does not
  affect rigor; the stored radii (`1e-30` on a scaled variance of order `200`) confirm it.
- **Metadata.** The result files record the script, helper and tensor hashes and the Julia
  version, but not the Nemo/FLINT versions, thread count or run time that the moments file
  records. A gap in provenance, not in correctness.

### 1.2 Brute force (new, shares no code with the script)

`review04_bruteforce.jl` builds the full state vector `Tr(A_{s₁}⋯A_{s_N})` as `3^N` exact integers
from the stored binary64 entries, builds `X` differently from the script (as `SWAP − 3 P₀` with
`P₀` the singlet projector, asserting `(X−1)(X+1)(X+2) = 0`), applies `H = Σ X` and `B = Σ X²`
bond by bond from the definition, and evaluates `E_λ = ⟨H⟩ − ⟨B⟩/M` and
`⟨(H − B/M)²⟩ − E_λ²` as exact rationals.

For the bond-dimension-26 tensor (`results/spin1_umps_D26.json`) I ran the script under review at
`N = 6, 8, 10, 12` for `M = 20000` (the production value), `M = 137` and `M = 3` (a value where
the `X²` term is not a small correction), and compared:

| `N` | arithmetic of the check | `M = 20000` | `M = 137` | `M = 3` |
|---|---|---|---|---|
| 6 | exact rationals | inside | inside | inside |
| 8 | exact rationals | inside | inside | inside |
| 10 | exact rationals | inside | inside | inside |
| 12 | binary64 (diagnostic) | agrees | agrees | agrees |

"Inside" means the exact rational energy lies in `[e_lo, e_hi]` (width `1e-10`) and the exact
rational variance in `[variance_lower, V]` (width `1e-14`); 18 exact comparisons, all pass. At
`N = 12` the comparison is in floating point with tolerances `1e-9`.

For the bond-dimension-100 production tensor (`results/spin1_umps_D100.json`) and the production
value `M = 20000` I ran the script at `N = 6, 8, 10` (11 min, 6 GB) and the exact brute force at
`N = 6` and `8`: energy and variance inside the enclosures at both lengths (4 exact comparisons).
The brute force at `N = 10` for this tensor was stopped for time (my state-vector routine is slow
at bond dimension 100), so the script output at `N = 10` is unchecked.

### 1.3 The production files without rerunning them

For a fixed state, `M·E_λ = M⟨H⟩ − ⟨B⟩` is affine in `M` and `M²·var_λ` is quadratic in `M`. The
three stored runs (`M = 5000, 10000, 20000`, 128 sites) therefore determine `⟨H⟩` and `var(H)` of
the Heisenberg ring, and these must agree with `spin1_umps_D100_moments.json`, which was produced
by a different run and reviewed in `review-02.md`. `review04_arithmetic.jl` checks this on the
stored ball midpoints:

- `⟨H⟩` from `(5000, 10000)` and from `(10000, 20000)`: both `−179.38995695665083838186`, equal
  to the moments file to all 23 digits shown;
- `var(H)` from the three runs: `1.915906528694e-7`, inside the moments-file enclosure
  `[1.9159065e-7, 1.9159066e-7]`;
- `⟨B⟩/L` in the stored state: `2.370566234`.

A wrong scaling by `M`, a wrong bond, or a mix-up of files would break this. It does not test
the `X²`-only parts (`var(B)` and the covariance), which are covered only by the short-ring brute
force above. The same script confirms that the stored decimals are the outward roundings of the
stored balls and that the recorded script, helper and tensor hashes match the files in the tree.

## 2. `string_order_arb.jl` and `energy_density_arb.jl`

### 2.1 Reading

- **String operator.** With `A[1], A[2], A[3]` the matrices of `S^z = −1, 0, 1`, the script uses
  the on-site factors `[-1, 0, 1]` (`S^z`) and `[-1, 1, -1]` (`exp(iπS^z)`), and
  `C_str = −Tr(Z U^{r−1} Z T^{N−r−1}) / Tr T^N`: `S^z` at site 0, the phase on the `r − 1` sites
  strictly between, `S^z` at site `r`, nothing on the remaining `N − r − 1` sites, overall minus
  sign. This is `−⟨S^z_0 exp(iπ Σ_{0<k<r} S^z_k) S^z_r⟩` with `r = N/2` (`N = 2^{k+1}`,
  `r − 1 = N − r − 1 = 2^k − 1`). The sign convention gives `+4/9` for the AKLT state, as the
  header says.
- **Lean side.** `szValue i = i − 1`, `parity i = 1` iff `i = 1`, `stringDiag a b` is
  `−s_a s_b Π_{k ∈ Ioo a b} parity`, and the theorems use `a = 0`, `b = L/2`. Both diagonal
  functions are invariant under `S^z → −S^z`, and so is the Heisenberg bond, so the result does
  not depend on which end of `Fin 3` is `S^z = +1`.
- **Sectors.** `Z`, `U`, `T` are insertions of diagonal one-site operators; they commute with the
  exchange of the two layers, so `c ≥ 0` with weight 2 is valid. One-site blocks are scaled by
  `2^{−2K}`, so here the traces are those of the true tensors (no common power of two is left).
- **Energy density.** `Tr(E[h] T^{N−2}) / Tr T^N` with `P = T^{2^{K−1}−1}`, `P² = T^{N−2}`,
  `P² T² = T^N`. `T` is scaled by `2^{−K₂}` instead of `2^{−2K₂}` and `E[h]` by `2^{−2K₂}`
  instead of `2^{−4K₂}`; numerator and denominator both carry `2^{N K₂}`, which cancels in the
  ratio (Arb exponents are unbounded, so there is no overflow at `N = 2^40`). The script stops if
  the final ball is wider than `1e-12`.
- **Rounding.** Both scripts take exact dyadic endpoints of the final ball and apply
  `dec_floor` to the lower and `dec_ceil` to the upper end.

### 2.2 Brute force

Same state vector as in 1.2; `C_zz` and `C_str` are sums over configurations from the definition,
and the energy per site is `⟨H⟩/N` with the independently built `X`.

| tensor | `N` | arithmetic | `C_zz(N/2)` | `C_str(N/2)` | energy per site |
|---|---|---|---|---|---|
| `D = 26` | 4 | exact | inside | inside | inside |
| `D = 26` | 8 | exact | inside | inside | inside |
| `D = 26` | 16 | binary64 | agrees to `1e-11` | agrees to `1e-11` | agrees to `1e-11` |
| `D = 100` | 4 | exact | inside | inside | not run |
| `D = 100` | 8 | exact | inside | inside | not run |

The exact rows compare exact rationals with the decimal enclosures of width `1e-10` (correlations)
and `1e-12` (energy per site, `energy_density_arb.jl` at `K = 2, 3, 4`). The `D = 100` rows use the production
tensor of the string-order file (script run at `N = 4, 8`, 5 min). The alternating sign of
`C_zz` (positive at `r = 2, 4, 8`, negative at `r = 3, 5` in my brute force) and the values
`C_str ≈ 0.42, 0.38, 0.369` behave as expected for the Haldane phase.

The README says both scripts were "checked against a brute-force state vector at 8 sites". No such
check was in the repository before this review; it is now reproducible with
`review04_bruteforce.jl`.

### 2.3 Not checked

The stored outputs themselves (`D = 100` at 64 to 1024 sites, `D = 64` at `2^10, 2^20, 2^40`
sites) were not recomputed. Internal consistency: the three energy-density midpoints agree to the
30 digits that the `K = 40` ball resolves, as they must for a ring energy that converges
exponentially; `−1.4014840337` (`D = 64`) is above the `D = 100` value `−1.4014840387` and both
are above the lower bound `−1.4014840488`. The squaring ladder at `K = 40` is exercised by my
tests only up to `K = 4`.

## 3. Lean

### 3.1 Axioms and forbidden constructs

`grep` finds no `sorry`, `axiom`, `admit` or `native_decide` in `RigorousRG/` (the one match is a
comment saying "No `native_decide`"). `#print axioms` (run with `lake env lean` on a scratch file
importing the built library) gives exactly `propext`, `Classical.choice`, `Quot.sound` for
`gapGT_add`, `gapGT_add_of_abs`, `le_eigenvalues_add`, `perturbed_gapGT`, `model_bondMatrix`,
`biquadratic_upper_of_seed`, `D100.Inputs.biquadratic_upper_decimal`,
`D100.Inputs.energy_density_decimal`, `Certified.string_order`, `D100.SzInputs.string_order_64`
and `string_order_1024`.

### 3.2 Definitions

- `hamiltonian L = ringHamiltonian exchange L`, `exchange = Σ_α S^α ⊗ S^α`.
- `biquadratic L = ringHamiltonian (exchange * exchange) L`; `biquadratic_eq_sum_mul` shows it is
  `Σ_j (bond operator)²` for `L ≥ 2`. This is the intended `B_L`.
- `perturbed lam L = hamiltonian L − lam • biquadratic L`, shown equal to the ring of the bond
  `X − λX²` and, for `λ ≥ 0`, to the Hamiltonian of an `RPRing` (`model_hamiltonian`), which is
  what monotonicity of the energy per site needs.
- `levelVector L m₀` is the unit eigenvector of level `m₀` from Mathlib's eigenbasis of
  `hamiltonian L`; the theorems take it with `m₀` a minimum of the spectrum. Since the gap is
  positive for even `L ≥ 56`, this is the ground state up to a phase, and a quadratic form does
  not see the phase.
- `GapGT e c` is `∃ m₀, ∀ m ≠ m₀, e m₀ + c < e m`. `gapGT_add` has the constant
  `Δ − (hi − lo)`; with `−4λL ≤ −λB_L ≤ −λL` this is `Δ − 3λL`, as stated.
- `stringOp`, `zzOp`: diagonal matrices of `stringDiag`, `zzDiag` (Section 2.1).

### 3.3 Direction of the inequality

`perturbed = H − λB`. For the unit ground vector `φ` of `H_L`:
`E₀(H^λ_L) ≤ ⟨φ, H^λ_L φ⟩ = E₀(H_L) − λ⟨φ, B_L φ⟩`, hence
`⟨B⟩ ≤ (E₀(H_L) − E₀(H^λ_L))/λ`; an **upper** bound on `E₀(H_L)` and a **lower** bound on
`E₀(H^λ_L)` are needed, and those are what the theorem uses (`u L`, and `(L/L₁) a` from
monotonicity). The signs are right. As a floating-point illustration, `review04_ed.jl` finds
`(E₀(H) − E₀(H − B/20000))·20000/N − ⟨B⟩/N ≈ 2.2e-5 > 0` on every ring from 4 to 14 sites.

### 3.4 Constants (exact rationals, `review04_arithmetic.jl`)

- Hypotheses of `biquadratic_upper_decimal` against the files: `−179.4051285806`,
  `−179.4051285805`, `0.00000064078395` are `e_lo`, `e_hi`, `V` at 128 sites in
  `spin1_umps_D100_biquadratic_M20000.json`; `−1.401484033654` is `per_site_hi` at `K = 40` in
  `spin1_umps_D64_energy_density.json`; the six `TrialBounds` of `D100.Inputs` are the rows of
  `spin1_umps_D100_moments.json`, whose SHA-256 is the one in the header of
  `SpinOneTrialD100.lean`; the 20 string and `zz` decimals of `SzInputs` are those of
  `spin1_umps_D100_string_order.json`.
- `t`: `e_hi − (ℓ − 4λL₁) = −179.4051285805 + 179.3899582340 + 0.0256 = 0.0104296535 ≤
  0.0104296536 = t < 3/20 − 3·128/20000 = 0.1308`.
- `a = e_lo − V/(0.1308 − t) = −179.4051339040…`, and
  `(u − a/128)·20000 = 2.371500506 ≤ 2.3716` with `u = −1.4014840336`,
  `−1.401484033654 + 3/2^40 ≤ u`. The bound is correct. It is `2.3715005`, so `2.3716` is the
  right rounding at four decimals (`2.3715` would be false by `5e-7`).
- `λ = 1/10000` gives `2.37233` and `λ = 1/5000` gives `2.37975`, as the README says.
- String order: for each length `w ≤ s²` and the four constants of each theorem are implied by
  the inputs widened by `2s + 2w` (recomputed exactly; the slack of `s` over `√w` is below
  `1e-10`).

### 3.5 Can the hypotheses be vacuous?

The hypotheses of `biquadratic_upper_decimal` are: `D100.Inputs ψ` (the purity seed, the 16-site
bound, six trial vectors), a vector on `2^40` sites with energy per site at most
`−1.401484033654`, and a vector `χ` on 128 sites with enclosed energy and variance for
`perturbed (1/20000) 128`. Lean cannot show these are jointly satisfiable; that is exactly what
the certified computations assert. I looked for contradictions among them and with what Lean
derives from them, and found none:

- the bounds on `E₀(L)/L` derived at 56, 64, 128 and 1024 sites are nested as monotonicity
  requires, and each lower bound is below the corresponding upper bound;
- the energy of `χ`, `−179.40513`, lies between the a priori lower bound
  `ℓ − 4λL₁ = −179.41556` and the upper bound `E₀(H_128) − λ·128 ≤ −179.39636` on the ground
  energy of `H^λ_128`, where it must lie;
- the `2^40`-site energy per site is above the proved lower bound `−1.4014840488`;
- the stored state satisfies them numerically to the extent tested in Sections 1 and 2.

So I have no evidence of vacuity, and the cross-check in 1.3 is evidence that the `χ` hypotheses
describe the same state as the reviewed moments.

One gap that is disclosed in the README and that I confirm: the hypotheses on `χ` (and on the
`2^40`-site vector) are stated in the Cartesian basis of `hamiltonian`, while the script works in
the `S^z` basis. For the Heisenberg ring the bridge is in Lean (`trialBounds_of_sz`); for
`perturbed` there is no Lean lemma. Mathematically it is immediate (`szFrame L` is a tensor power
of one on-site unitary, and it conjugates the bond `X`, hence `X²`), but it is "by inspection".
Likewise there is no instantiated Lean lemma that the ring matrix-product state's moments for the
bond `X − λX²` are the traces the script computes.

### 3.6 Do the statements say what the README claims?

Yes, with the qualifications in Section 5. In particular:

- `D100.Inputs.biquadratic_upper_decimal` concludes
  `qform (biquadratic L) (levelVector L m₀) ≤ 2.3716 * L` for every even `L ≥ 128` and every
  minimal level `m₀`. This is the README's displayed inequality.
- `SzInputs.string_order_N` concludes, for a minimal level `m₀`, two-sided bounds on
  `qform (stringOp 0 (N/2)) (groundZ N m₀)` and on the `zzOp` form, with `groundZ` the eigenvector
  in the `S^z` basis. The README table rounds all 20 endpoints outward correctly.
- `D100.Inputs.energy_density_decimal` is as displayed in the README.

## 4. Is `⟨(S·S)²⟩ ≈ 2.3706` per bond plausible, and is `2.3716` threatened?

Floating-point Lanczos (`review04_ed.jl`, sector `S^z = 0`, not a certificate):

| `N` | `E₀/N` | `⟨B⟩/N` in the ground state |
|---|---|---|
| 4 | −1.5000000 | 2.666667 |
| 6 | −1.4362372 | 2.501718 |
| 8 | −1.4171195 | 2.443923 |
| 10 | −1.4094130 | 2.415817 |
| 12 | −1.4057963 | 2.399847 |
| 14 | −1.4039381 | 2.389997 |

- The values decrease with `N`; the successive differences are `0.165, 0.058, 0.028, 0.016,
  0.0098`, with ratios `0.35, 0.49, 0.57, 0.62` drifting toward the asymptotic
  `e^{−2/ξ} ≈ 0.72` (`ξ ≈ 6`). Continuing the differences with ratios rising to `0.72` gives a
  limit of `2.369 ± 0.003`. This is compatible with the trial-state value `2.37057` and with the
  bound `2.3716`; the extrapolation is too crude to distinguish them, and it does not contradict
  either.
- Consistency with the bond spectrum: with weights `p₂, p₁, p₀` on total bond spin 2, 1, 0,
  `⟨X⟩ = p₂ − p₁ − 2p₀ = −1.4015` and `⟨X²⟩ = p₂ + p₁ + 4p₀ = 2.3706` give
  `p₀ = 0.457, p₁ = 0.516, p₂ = 0.028`, all in `[0, 1]`.
- **Short rings violate the number `2.3716`**: the ground-state value is `2.39` at 14 sites and
  approaches the limit from above. This does not contradict the theorem, which is for `L ≥ 128`,
  where the finite-size correction (of order `e^{−L/ξ}`) is far below `1e-3`. It does mean that
  the restriction `L ≥ 128` cannot be dropped from any statement of the result, and that the
  bound's margin over the true value (`≈ 1e-3`) is small compared with finite-size effects at
  short lengths.
- The margin is accounted for: `2.3715005 − 2.3705662 = 9.3e-4`, of which `8.3e-4` is the
  variance term `V/(Δ′ − t)·(1/128)/λ` and `1.0e-4` is `(u − E_trial/128)/λ`.

## 5. Overstatements and inaccuracies in the write-up

1. **`draft.md`, Section 3, string order: two endpoints rounded inward.** The draft says the
   string order lies "in `[0.3702, 0.3785]` at 64 sites and `[0.3577, 0.3910]` at 1024 sites". The
   theorems give `[0.3701766765, 0.3784655658]` and `[0.3576813068, 0.3909689305]`. The lower
   ends `0.3702` and `0.3577` are larger than what is proved (by `2.3e-5` and `1.9e-5`). They
   should read `0.3701` and `0.3576` (or carry more digits, as the README table does correctly).
2. **`draft.md`, Section 3, last sentence:** "Three independent adversarial reviews … found no
   error in the theorems or enclosures." Reviews 01 to 03 did not cover `string_order_arb.jl`,
   `energy_density_arb.jl`, `biquadratic_moments_arb.jl`, `GapStability.lean`,
   `SpinOneBiquadratic*.lean` or the string-order theorems; review 03 covered the Lean side of the
   energy density only. Placed directly under the string-order and biquadratic bullets, the
   sentence reads as if it covered them. (This review now covers them, with the limits stated in
   Section 6.)
3. **README, "checked against a brute-force state vector at 8 sites" (string order) and
   "validated against brute force at 8 sites only" (biquadratic).** No script or log for either
   check was committed, so the claims were not reproducible. They are now, and more widely
   (Sections 1.2, 2.2).
4. **README heading "A local observable at every length"** and `draft.md` "A local observable at
   every length" / "one bond observable, one-sided: done" under "statements at infinite length".
   What is proved is a one-sided bound on the bond **average** `(1/L)⟨Σ_j X_j²⟩` for every
   **even** `L ≥ 128`. That each single bond has this expectation follows from translation
   invariance of the unique ground state, which is not formalized; nothing is formalized about an
   infinite chain; and the bound fails for short rings (Section 4). The body text of the README
   is accurate; the headings promise a little more.
5. **README, "The variational value in the trial state is `≈ 2.37057`, so the bound is within
   `10⁻³`."** Within `10⁻³` of the trial-state value. The true ground-state value has no certified
   lower bound close to it at all lengths, so nothing certified says that the bound is within
   `10⁻³` of the truth. (At the certified lengths a two-sided statement is available from the
   fidelity bound and `abs_qform_biquadratic_sub_le`: at 128 sites
   `|⟨B⟩/L − 2.37057| ≤ (3/2)(2√w + 2w) ≈ 0.0088`. It is not stated or instantiated.)
6. **README, "hidden order without conventional order, on finite rings."** The bound
   `|⟨S^z_0 S^z_{L/2}⟩| ≤ 0.017` at 1024 sites is entirely the fidelity width (the value in the
   stored state is below `1e-10`); it is a correct statement, but it is one correlation at one
   distance per length, and "no conventional order" is a reading of it, not a theorem.
7. **Stale sentences in the README.** "Open on this route" still lists "an independent review of
   `umps_moments_arb.jl`" (done in review 02) and "formalize the transfer-matrix formula for
   `⟨H²⟩`" (done in `RingMPSVariance.lean`). "Known weaknesses: … the Lean constants were typed
   from the script output" applies to the bond-dimension-26 chain only.
8. **`SpinOneBiquadraticD100.lean` docstring**: "the bound is within `10⁻³` of it" (the
   variational value) is accurate as worded.

## 6. What remains unverified

- The production runs: `D = 100` at 128 sites for `H^λ` (three values of `M`), `D = 100` string
  order at 64 to 1024 sites, `D = 64` energy density at `2^10, 2^20, 2^40` sites. Not rerun
  (memory and time). Support: the scripts pass exact brute force on short rings, the recorded
  hashes match the scripts and tensors in the tree, and the three `H^λ` runs reproduce the
  separately reviewed Heisenberg energy and variance (Section 1.3).
- FLINT/Arb, GMP and Julia's `BigInt` are trusted, as in the earlier reviews.
- The identification of the vectors in the Lean hypotheses with the stored matrix-product states
  (Section 3.5), and the purity seed and the 16-site bound inside `D100.Inputs`, which were
  outside the scope of this review.
- The squaring ladder of `energy_density_arb.jl` beyond `K = 4` and the precision claim
  ("each squaring loses a few bits") were not tested independently; the script's own width check
  (`< 1e-12`) guards the output.
- The Lanczos numbers in Section 4 are floating point and the extrapolation is informal.

## 7. How to rerun

From the repository root, with `OPENBLAS_NUM_THREADS=1`:

```sh
# outputs of the scripts under review on the bond-dimension-26 tensor, into a scratch directory
T=code/rigorous-rg/results/spin1_umps_D26.json; S=/tmp/review04; mkdir -p $S
for M in 20000 137 3; do
  julia -t 4 --project=code/julia code/rigorous-rg/scripts/biquadratic_moments_arb.jl \
    $M $T $S/biq_M$M.json 6 8 10 12
done
julia -t 4 --project=code/julia code/rigorous-rg/scripts/string_order_arb.jl $T $S/string.json 4 8 16
julia -t 4 --project=code/julia code/rigorous-rg/scripts/energy_density_arb.jl 256 $T \
  $S/density.json 2 3 4
# brute force: exact (13 s), then binary64 (1 min, 1.5 GB)
julia -t 4 --project=code/julia code/rigorous-rg/scripts/review/review04_bruteforce.jl $T $S 4 6 8 10
julia -t 4 --project=code/julia code/rigorous-rg/scripts/review/review04_bruteforce.jl --float \
  $T $S 12 16
# constants, hashes, cross-check of the production files (seconds)
julia --project=code/julia code/rigorous-rg/scripts/review/review04_arithmetic.jl
# the same with T=code/rigorous-rg/results/spin1_umps_D100.json at N = 6 8 (biquadratic, M = 20000)
# and N = 4 8 (string order) takes about 20 min and 8 GB
# Lanczos diagnostic (30 s)
julia --project=code/julia code/rigorous-rg/scripts/review/review04_ed.jl 4 6 8 10 12 14
```
