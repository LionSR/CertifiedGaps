# Review 03: the kernel-checked Ising matrix-product theorem and the block bound

Scope: `code/rigorous-rg/RigorousRG/IsingGroundState.lean` (`ground_state_64`,
`ground_state_1024`, `ground_state_65536`) with its import cone, and `RingSubadditive.lean`,
`SpinOneEnergyDensity.lean`, `SpinOneWindow.lean`. Branch `claude/rigorous-rg` at `f748397`.
Adversarial reading plus independent numerics. No existing file was edited.

**Verdict.** No error found in the three Ising theorems or in the block bound. Each theorem says
what the README section "Route 1, closed loop" says, has no hypotheses, and depends only on
`propext`, `Classical.choice`, `Quot.sound`. Two documentation findings (F1, F2) and three
remarks (F3 to F5), none affecting correctness.

## Findings, by severity

### F1 (low, documentation): a README sentence is contradicted by a theorem in the same branch

`code/rigorous-rg/README.md:106-107` says "A matching rigorous *upper* bound in the limit needs
the energy of the state at every length, which is not done."
`RingSubadditive.lean:428` (`energy_density_upper_all`) and `SpinOneWindow.lean:41`
(`D100.Inputs.energy_density`) prove that one trial vector on one ring of `q` sites gives
`E₀(L) ≤ (u + 3/q) L` for every even `L ≥ 2`. The sentence is stale. What is true: no numerical
`u` at a large `q` has been certified, so no number for the upper end is stated anywhere.

### F2 (low, documentation): `RingSubadditive.lean` and `SpinOneWindow.lean` are not in the README

The file list of the README (lines 60-84) stops at `SpinOneEnergyDensity.lean`. The theorems
`ground_mul_le`, `energy_density_upper_all`, `D100.Inputs.energy_window`,
`D100.Inputs.energy_density` are not described, and their hypotheses (`D100.Inputs`, which
contains `Seed56`, `ring16` and six `TrialBounds`, all certified outside Lean) are therefore
not stated next to them.

### F3 (remark): the weight is defined through a chosen eigenbasis; no choice-free corollary

`eigWeight hH ψ m₀ = ‖((eigU hH)ᴴ ψ) m₀‖²` (`GapVariance.lean:118`), with
`eigU = Matrix.IsHermitian.eigenvectorUnitary` (a `Classical.choice`). It equals
`|⟨φ₀, ψ⟩|²` for `φ₀ = eigU e_{m₀}` (`Observable.lean:173`, proved), and `φ₀` is a unit
eigenvector of the level `m₀` (`mulVec_eigU_single`, `nsq_eigU`, proved). The first conjunct
of each theorem makes the level `m₀` nondegenerate (the eigenvalue family is indexed by all
`2^L` configurations, with multiplicity), so every unit ground vector is a phase times `φ₀` and
the weight does not depend on the choice. The statement therefore suffices. This last step is
standard linear algebra and is not formalized: there is no lemma of the form "for every unit
`x` with `H x = E₀ x`, `|⟨x, ψ⟩|² = eigWeight … m₀`". Verified by reading.

### F4 (remark): the certified numbers are conservative by about two orders of magnitude

Not a defect. The true gap is larger than `0.392` (it is the false-vacuum splitting `≈ 0.0992 L`
on short rings and saturates later), and the weight bound is `V / (Δ(Δ − t))` with that `Δ`.
Brute force at `L = 12`: weight outside the ground state `1.46e-9`, variance `2.57e-8`; the
bound `8.923e-7` at `L = 64` scaled by `12/64` is `1.7e-7`. The README's "weight ≤" column is an
upper bound, as labeled.

### F5 (remark): not rerun

The kernel replay of `IsingGroundState.lean` was not forced (memory). `lake build --no-build
RigorousRG.IsingGroundState RigorousRG.SpinOneWindow` reports "All targets up-to-date", so the
`.olean` files examined are those of the current sources. The README's build time (10 s) and
the `L = 2^20` out-of-memory statement were not checked.

## What was checked, and how

### 1. Statement (by reading, down to Mathlib; items marked "ran" were also executed)

- `IsingLongitudinal.model g h` (`code/lean/CertifiedGaps/Models/IsingLongitudinal.lean:32`):
  `C _ = pauliZ`, `o = -g X - h Z`, `refl = 1`. Ran: the three equalities at `(1/4, 1/20)` hold
  by `rfl` in a scratch file.
- `RPRing.hamiltonian L = ∑ⱼ bondOp j (finRotate L j) (−Z⊗Z) + ∑ⱼ siteOp j o`
  (`Ring/Model.lean:117-131`): one bond per site including the closing bond `L−1 → 0`, the
  on-site term once per site. Signs as claimed. `L = 64, 1024, 65536` are even and `≥ 6`
  (`by decide`), not degenerate cases.
- `spectrum L = (hamiltonian_isHermitian L).eigenvalues`, a family over `Fin L → Fin 2`, with
  multiplicity (`Ring/Model.lean:176`). `GapGT e c = ∃ m₀, ∀ m ≠ m₀, e m₀ + c < e m`
  (`PurityCriterion.lean:342`), so the first conjunct is "nondegenerate ground level, gap
  `> 0.392`", and `m₀` is forced to be the minimum; `certified_of_bounds`
  (`IsingMPS.lean:99`) identifies the `m₀` of the certificate with the `m₀` of the gap.
- `nsq x = Re(x̄ · x)`, `qform A x = Re(x̄ · A x)` (`Spectral/Basic.lean:40-43`).
- `ringMPS A L s = Tr(A(s 0) ⋯ A(s (L−1)))` (`RingMPS.lean:103-113`), `tensor = realTensor
  tensorZ`, index `0` is `Z = +1` (`pauliZ 0 0 = 1`, `zR 0 = 1`).
- The factor 20: `bondZ = −20 Z⊗Z − (5X + Z)⊗1`, `ringHamiltonian bondC L = 20 H_L` for
  `L ≥ 2` (`IsingRing.lean:87-116`, proved). Ran: brute force with the original definition and
  my transfer-matrix evaluation with the scaled bond agree (item 4).

### 2. Vacuity and the Boolean checks (by reading)

- `0 < nsq (ringMPS tensor L)` is a conjunct of each theorem, from `decide (0 < N)` with
  `N = Tr T^L` (`IsingMPS.lean:125-128`, `RingMPSKernel.lean:205`).
- `cwCheck` (`IsingRing.lean:233`): for all `s < 2^L`, `0 < v[s]` and
  `lam · v[s] ≤ den · (20 H v)[s]`; `spectrum_ge_of_cwCheck` proves `lam/(20 den) ≤` every
  eigenvalue, with `den > 0`. Direction and scaling are right; the positivity test also rules
  out a short list (`getD … 0`).
- `trialCheck` (`IsingMPS.lean:125`): `elo(20N) ≤ E·dE`, `E·dE ≤ ehi(20N)`,
  `(SN − E²) dV ≤ Vn · 400 N²` for the moments `(N, E, S)` of `20 H`; `trialBounds_of_check`
  turns them into `elo/dE ≤ ⟨H⟩ ≤ ehi/dE`, `⟨H²⟩ − ⟨H⟩² ≤ Vn/dV` with `dE, dV > 0`. Correct.
  The moments are computed, not supplied (`ringMPS_momentsZ`), and `expOf bits = L − 3` is
  proved. Ran: `expOf` of the three bit lists is `61`, `1021`, `65533` (`decide`).
- `certificate` (`Certificate.lean:39`): hypotheses and conclusion as in the docstring; the
  a priori bound is `(L/6)·a` from `RPRing.mul_le_spectrum` (even `p ≤ q`).
- Arithmetic by hand: `e_hi − (64/6)(−6.391774806848) = 6.005e-8 ≤ t = 6.01e-8`;
  `1.371e-7 / (0.392 (0.392 − t)) = 8.922e-7 ≤ 8.923e-7`.

### 3. Axioms and escape hatches (ran)

Scratch file `/tmp/review03_lean_k7q/Ax.lean`, `lake env lean`, no error:

```
'RigorousRG.Ising.ground_state_64'    depends on axioms: [propext, Classical.choice, Quot.sound]
'RigorousRG.Ising.ground_state_1024'  depends on axioms: [propext, Classical.choice, Quot.sound]
'RigorousRG.Ising.ground_state_65536' depends on axioms: [propext, Classical.choice, Quot.sound]
'SeedKernel.Ising.ising_gap'          depends on axioms: [propext, Classical.choice, Quot.sound]
```

The same three axioms for `gapGT`, `spectrum6_ge`, `trial_65536`,
`SpinOneHeisenberg.energy_density_upper_all`, `ground_mul_le`, `D100.Inputs.energy_density`,
`norm_sq_star_eigU_single_dotProduct`. No `sorryAx`, so the `sorry` of
`IsingLongitudinal.seeds` (same file as the model) and those of other model files are outside
the cone; no `Lean.ofReduceBool` or `Lean.trustCompiler`, so no `native_decide`.

`grep` over `code/rigorous-rg/RigorousRG/`, `code/lean/SeedKernel/Ising/`,
`code/lean/SeedKernel/*.lean` for `sorry`, `native_decide`, `axiom`, `unsafe`,
`implemented_by`, `extern`, `opaque`, `ofReduceBool`, `skipKernelTC`, `set_option`: only
`maxRecDepth` and `maxHeartbeats` in the generated seed files, and words in comments.

### 4. Independent numerics, Ising ring (ran)

`code/rigorous-rg/scripts/review/ising_ring_review03.jl` (46 s). Parts A, B are `Float64`
diagnostics; parts C, D are exact integer arithmetic.

| `L` | `E₀(L)` | `E₀(L)/L` | gap | MPS `⟨H⟩ − E₀` | MPS variance | weight outside |
|---|---|---|---|---|---|---|
| 4 | −4.261185562280 | −1.065296390570 | 0.3968 | | | |
| 6 | −6.391774806847 | −1.065295801141 | 0.5952 | 5.09e-9 | 1.38e-8 | 4.39e-9 |
| 8 | −8.522366405702 | −1.065295800713 | 0.7936 | 4.03e-9 | 1.71e-8 | 9.75e-10 |
| 10 | −10.652958007124 | −1.065295800712 | 0.9920 | 5.04e-9 | 2.14e-8 | 1.21e-9 |
| 12 | −12.783549608548 | −1.065295800712 | 1.1904 | 6.04e-9 | 2.57e-8 | 1.46e-9 |

- `E₀(L)/L` is nondecreasing along even `L` and has converged to `−1.065295800712` at `L = 10`.
  The theorem's window for `E₀(64)/64` is `[−1.065295805687, −1.065295800203]`, which contains
  it; so do the windows at 1024 and 65536 (`[−1.0652958056…, −1.0652958002…]`).
- All gaps exceed `0.392`.
- Collatz–Wielandt: `E₀(6) − (−6.391774806848) = 8.1e-13 ≥ 0` (`Float64`). On integers, with
  the vector parsed from the Lean source, `cwCheck` holds and
  `min_s (Hv/v)(s) − a = 7.5e-13`.
- Moments at `L = 64` and `1024` in `BigInt`, by the correlator sum `L ∑_k ⟨h₀ h_k⟩` over
  site transfer matrices (a formula different from the geometric sum of
  `RingMPSVariance.lean`): `⟨H⟩ = −68.178931213367`, variance `1.370997e-7` at 64;
  `⟨H⟩ = −1090.862899413874`, variance `2.193596e-6` at 1024. The four `trialCheck`
  inequalities hold at both lengths. The variance per site, `2.14e-9`, equals the brute-force
  value at `L = 12`. `L = 65536` was not recomputed.
- Weight outside the ground state: `1.2e-10` per site by brute force, against the certified
  `1.39e-8` per site (see F4).

### 5. Block bound (by reading and ran)

- `energy_density_upper_all` (`RingSubadditive.lean:428`): hypotheses `2 ≤ q`, `0 < nsq φ`,
  `qform (hamiltonian q) φ ≤ u * q * nsq φ`, `2 ≤ L`, `Even L`; conclusion: a minimal level
  `m₀` of the ring of `L` sites with `spectrum L m₀ ≤ (u + 3/q) L`. As described. The proof
  cuts the ring of `L q` sites into `L` blocks and descends to `L` by monotonicity
  (`energy_density_upper`, even `p ≤ q`); both lengths are even.
- `ground_mul_le` (`:410`): `(∃ k, spectrum q k ≤ a) → ∃ k, spectrum (m q) k ≤ m (a + 3)`,
  `q ≥ 2`, `m ≥ 1`; equivalent to `E₀(m q) ≤ m (E₀(q) + 3)`.
- The constant: `−2 ≤ S·S ≤ 1` for spin 1 (eigenvalues `−2, −1, 1`), so `hi − lo = 3`.
- `D100.Inputs.energy_density` (`SpinOneWindow.lean:41`): conditional on `D100.Inputs`; the
  lower end is `−1435.1196658712/1024 = −1.40148404870 ≥ −1.4014840488`.
- Brute force, `code/rigorous-rg/scripts/review/spin1_block_bound_review03.jl` (75 s,
  `Float64`, sector `Σ S^z = 0`): `E₀(2..10) = −4, −3, −6, −6.531129, −8.617423, −9.572198,
  −11.336956, −12.480040, −14.094130`. `E₀(m q) ≤ m (E₀(q) + 3)` holds for all 17 pairs with
  `m q ≤ 10` (smallest slack with `m ≥ 2`: `4.0` at `q = 2, m = 2`); `E₀(L) ≤ (E₀(q) + 3) L/q`
  holds for all `q = 2..10`, even `L = 2..10` (smallest slack `1.56`); `E₀(L)/L` is
  nondecreasing along even `L`. The largest observed `E₀(m q)/m − E₀(q)` with `m ≥ 2` is
  `1.18`, so `3` is not attained on these data. No counterexample.

## Not checked

The proofs inside `SeedKernel/Ising/Seed.lean` (the seed) and `CertifiedGaps/Ring/Gap.lean`
(the criterion) were not read; they are covered only by the axiom check. The generator
`scripts/ising_ground_state_lean.jl` was not read (Lean rechecks its constants).
