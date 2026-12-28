# Adversarial review 02: Arb moment enclosures and generated chains (`code/rigorous-rg`)

Date 2026-12-28, branch `claude/rigorous-rg`. The branch moved during the review (`cf04b35` →
`8026e8f`); the reviewed files did not change: `scripts/umps_moments_arb.jl` (SHA-256
`5adfe3f6…839e6`, equal to `script_sha256` in both moments files), `scripts/chain_lean.jl`,
`results/spin1_umps_D{100,64}_moments.json`, `RigorousRG/SpinOneTrialD{100,64}.lean`, and the
"Route 1" text of `code/rigorous-rg/README.md`. No existing file was edited. New files:
`code/rigorous-rg/scripts/review/bruteforce_ring.jl`, `…/review/norm_scale_check.jl`, this report.

**Verdict.** I could not break the enclosures. The formula, the sector reduction, the addition
chain, the arithmetic model, and every rounding direction are correct, and an exact brute-force
computation that shares no code with the script lands inside every interval it produces for
both tensors at `N = 6, 8, 10, 12`. One README sentence is false ("eleven significant
digits"), one internal quantity of the script is mis-scaled without affecting any stored number,
and the bond-dimension-100 production run was not repeated by me.

## Findings, by severity

### F1 (medium, README). "known to eleven significant digits" is false; it is eight

`README.md:95`. `D100.Inputs.certified_1024` gives
`−1435.1196658712 ≤ E₀(1024) ≤ −1435.1196556527`, width `1.02e-5`, relative width `7.1e-9`.
The two bounds agree in the digits `1435.1196` and differ in the ninth (`…66` against `…56`);
both round to `1435.1197` (8 digits) and to different 9-digit numbers. The table states eleven
digits of each *bound*, not of `E₀`. The per-site form has the same accuracy (`7e-9`).
The other sentences check out: `1 − 0.0000681249 = 0.99993188 ≥ 0.99993`; per-site bound
`−1.4014840488` is `Inputs.energy_per_site_lower` verbatim; all six table rows equal the Lean
constants (weights and widths rounded up); D64 weights `1.015e-4 … 1.853e-3` match
"`1.0e-4 … 1.9e-3`".

### F2 (low, script; no effect on stored bounds). The `norm` ball is not `⟨ψ|ψ⟩`

`umps_moments_arb.jl:372` rescales a `k`-site block by `2^{-kK}`, but the block is built from
two layers of `Ã = 2^K A` (`insertion_block`, line 261: `qv·pv`, each a product of `k` factors),
so it carries `2^{2kK}`. Every trace therefore carries the common factor `2^{NK}`. It cancels
exactly in `N·m1/nrm` and `N·m2/nrm` (lines 463–465), so energy and variance are unaffected,
but the docstring (lines 356–357, "all blocks are scaled to the tensors A exactly") and the
returned `norm` are wrong. Verified by running `review/norm_scale_check.jl` on D64, `N = 6`,
`K = 65`: the ball does **not** contain the exact `⟨ψ|ψ⟩ = 5.2707…` and does contain
`2^{390}⟨ψ|ψ⟩`. The `--trial26` validation cannot see this (`K = 0` for integer tensors), so the
line "norm inside the ball" of that validation tests nothing about the scaling. Fix: shift by
`-2k·K`, or drop the claim. `norm` is not stored in the JSON.

### F3 (low, coverage). What was and was not rerun for bond dimension 100

The stored D100 numbers at `N = 56 … 1024` were not recomputed by me (6 GB, 25 min, memory
shared with other jobs on the machine; two of my runs were OOM-killed). Evidence for them is
indirect: (a) same script hash as the file I tested; (b) the script is exact-checked on the same
D100 tensor at `N = 6 … 12` (below), which exercises the reader, the integer blocks, the `c ≥ 0`
weighting and the combine rule on the 2004-dimensional sector; (c) the production exponents
`53, 61, 125, 253, 509, 1021` use the addition chain, which I checked by simulation (valid for
these and for 2000 random exponent lists) and through `--trial26` at exactly these six lengths
(all exact rationals inside the balls, 26 s); (d) the D64 production run was repeated in full
(see "Runs"). `--full` (no `c ↔ −c` symmetry) has still only been run on bond dimension 26; my
brute force covers that gap for D64 and D100 at small `N`, and the symmetry argument does not
depend on `N`.

### F4 (low, README/Lean wording). Which vector, which basis

`Inputs ψ` quantifies over an arbitrary family `ψ`; nothing in `SpinOneTrialD100.lean` ties
`ψ L` to the stored tensor, and `hamiltonian L` is in the Cartesian basis
(`CertifiedGaps/Local/SpinOne.lean:60,100`) while the script works in the `S^z` basis. The
README paragraph for D100 (`README.md:78-84`) says "the vectors are the ring states …" without
saying that the Lean vector is the basis-rotated one and that the identification is outside
`D100.Inputs`. (The bridge `trialBounds_of_sz` in `SpinOneSzFrame.lean` and the newer
`RingMPSVariance.lean` address this; I did not review them.) The energy bounds do not depend on
the basis; the fidelity statement is about `szFrame L *ᵥ ψ_MPS`.

### F5 (cosmetic)

- `umps_moments_arb.jl:440`: `N ≥ 6` is stricter than needed; the formula as coded
  (`m = N − 3 ≥ 1`, `S_{N−4}`) is valid for `N ≥ 4`. Harmless.
- `umps_moments_arb.jl:151`: the token check locates `"1":[` by regex in the raw text; it works
  for these files (`"multiplets_2j":{"1":7…}` is not followed by `[`) but is fragile. It guards
  only the parser, not the mathematics.
- JSON field `energy_shift_per_bond` describes `round(-1.4014840·2^32)/2^32`; the code rounds the
  binary64 value of `-1.4014840` (line 446). Any dyadic shift is rigorous; the description is
  loose, not wrong in effect.
- `chain_lean.jl:10`: "Lean rechecks each inequality with `norm_num`" is accurate (see below),
  but the *inputs* `trialN` are not rechecked by anything; there is no `check.jl`.

## What I checked and found correct

### 1. `umps_moments_arb.jl`, by reading (all lines)

- **`⟨H'²⟩` on a ring** (lines 18–22, 375–390, 418). Ordered bond pairs: `N` equal, `2N`
  overlapping (`h₁₂h₂₃ + h₂₃h₁₂` per site, including the pair that wraps), `N(N−3)` disjoint
  (bond 1 with bonds `3 … N−1`: `S_{N−4}` has `N−3` terms, `E[h']·S_{N−4}` spans
  `2 + (N−4) + 2 = N` sites). Exponents `N−3` (three-site insertions) and `N−4` are right.
  Translation invariance of the trace justifies the factor `N`.
- **Combine rule** `G(m+n) = (TᵐTⁿ, TᵐS_{n−1} + S_{m−1}Tⁿ)` (line 397): split
  `Σ_{a+b=m+n−1}` at `a ≥ m`. Correct. `measure` uses `P = T^{N−3}`, `S = S_{N−4}`.
- **Shift**: `h' = h − e₀` per bond, `e₀ = p/2^{32}` exact; `⟨H⟩ = N e₀ + ⟨H'⟩` (line 464, the
  dyadic is converted exactly: integer over a power of two, ball division), variance of `H'`.
- **Bond matrix** (lines 191–201): diagonal `s·t`, flips `(s,t) → (s±1, t∓1)` with entry
  `√2·√2/2 = 1`. Word index and `kron` order agree (checked at line 218).
- **Sectors** (lines 129, 363–367, 451–457): the charge rule is checked on every stored entry
  against the file's `charges_2q`; operators conserving `S^z` preserve `c`; `insertion_block`
  errors if an entry leaves the sector. Layer exchange sends the sector `−c` block of `E[X]` to
  the sector `c` block of `E[Xᵀ]` by a permutation; all `X` are symmetric (asserted, line 420),
  every trace is of a product of such blocks, so weight 2 for `c > 0` is exact.
- **Conversions**: `Q(x)` exact; `K` = max dyadic exponent, non-dyadic rejected; integer blocks
  in `BigInt` (threads write disjoint rows); `RR(ZZ(·))` is `arb_set_round_fmpz` (radius
  included), `ldexp` is `arb_mul_2exp_si` (exact) — both confirmed in the Nemo 0.57 source;
  `arb_dot` call signature matches FLINT (`res, initial, subtract, x, xstep, y, ystep, len,
  prec`); matrix products, sums and the division are ball operations.
- **Ball → decimal** (lines 341–349, 475–504): `arb_get_interval_fmpz_2exp` gives exact dyadic
  endpoints; `e_lo = floor(lower endpoint)`, `e_hi = ceil(upper endpoint)`,
  `V = ceil(upper endpoint)`, `variance_lower = floor(lower endpoint)`, in exact rationals.
  Signs handled correctly for negative numbers (`fld`/`cld`, then `abs` for printing). A norm
  ball containing zero aborts.
- **Float64 in the bound path**: none. Float64 appears only in the shift before it is rounded to
  a dyadic, in the reported radii, and in timings.

### 2. Independent exact test (run)

`review/bruteforce_ring.jl`: integer state vector `2^{NK}ψ` over all `3^N` configurations from
the stored triplets (`Rational{BigInt}(Float64)`), `H` applied site by site from
`S^zS^z + (S⁺S⁻ + S⁻S⁺)/2`, `E` and the variance as exact rationals, compared exactly with the
decimals the script wrote for the same `N`. Basis: JSON keys `"-1","0","1"` are `s`; triplets
`[i, j, value]`, 1-based; `H` is invariant under `s → −s` and ring reversal, so no convention
can hide an error. Feeding the D100 vector against the D64 bounds fails as it should.

| state | `N` | exact `E` | script `[e_lo, e_hi]` | exact variance | script `[variance_lower, V]` |
|---|---|---|---|---|---|
| D64 | 6 | −8.616809444037545087 | [−8.6168094441, −8.6168094440] | 2.383667398176397e-3 | [0.00238366739817, 0.00238366739818] |
| D64 | 8 | −11.336512253425611516 | [−11.3365122535, −11.3365122534] | 1.314992907001663e-3 | [0.00131499290700, 0.00131499290701] |
| D64 | 10 | −14.093830297143639268 | [−14.0938302972, −14.0938302971] | 7.237384203457607e-4 | [0.00072373842034, 0.00072373842035] |
| D64 | 12 | −16.869385988747040875 | [−16.8693859888, −16.8693859887] | 3.524604146139048e-4 | [0.00035246041461, 0.00035246041462] |
| D100 | 6 | −8.617360097075729407 | [−8.6173600971, −8.6173600970] | 2.835153877999055e-4 | [0.00028351538779, 0.00028351538780] |
| D100 | 8 | −11.336933438591059628 | [−11.3369334386, −11.3369334385] | 1.223095249369344e-4 | [0.00012230952493, 0.00012230952494] |
| D100 | 10 | −14.094113319489046070 | [−14.0941133195, −14.0941133194] | 7.657661482250768e-5 | [0.00007657661482, 0.00007657661483] |
| D100 | 12 | −16.869542462529461267 | [−16.8695424626, −16.8695424625] | 4.741139152294010e-5 | [0.00004741139152, 0.00004741139153] |

All sixteen exact values are inside. They also agree with the midpoints of the script's balls
to all printed digits (27–36), e.g. D100, `N = 12`: ball
`[-16.86954246252946126658381079048462 ± 7.0e-33]`, exact `…790485`.

### 3. `chain_lean.jl` and the Lean files (run + read)

- Running a copy of the generator (output redirected) on both moments files reproduces
  `SpinOneTrialD100.lean` and `SpinOneTrialD64.lean` byte for byte; the SHA-256 in each Lean
  header equals that of the moments file on disk.
- `Inputs.trialN` carries the strings `e_lo`, `e_hi`, `V` of the JSON verbatim (lines 81–86 of
  the generator print `r.e_lo`, `r.e_hi`, `r.V`; implied by the byte-identical regeneration).
- Rounding in the generator: `t = up(e_hi − ℓ)`, `ℓ_new = down(e_lo − V/(Δ − t))`,
  `w = up(V/(Δ(Δ − t)))`, per-site constant `down`. All in the safe direction, and irrelevant
  for soundness: `lower_step`/`certified_step` state `ht`, `htΔ`, `hb`, `hw` with `e_lo, e_hi, V`
  fixed by unification with `h.trialN` and `a` by the previous bound, so the `norm_num` goals
  contain the stated constants and a wrong generator constant would fail the build.
- `Certified.of_lower` (`SpinOneTrial.lean:187`) only replaces the lower bound by another proved
  bound on the whole spectrum; sound. At 512 and 1024 the lower bound is monotonicity from the
  shorter ring, as the README table states.
- `lake build RigorousRG` succeeds; `#print axioms` of `D100.Inputs.certified_56`,
  `certified_1024`, `energy_per_site_lower`, `D64.Inputs.certified_1024`:
  `propext, Classical.choice, Quot.sound`. No `sorry`/`native_decide` in `RigorousRG/`.

### 4. Vacuity (arithmetic check against the literature)

`D100.Inputs` is not contradicted by known values. With `e_∞ = −1.401484038971`:

| `L` | `lower/L` | `e_hi/L` | relation |
|---|---|---|---|
| 56 | −1.4014843274 | −1.4014843174 | both `< e_∞`, as monotonicity of `E₀(L)/L` requires of `E₀(56)/56` |
| 64 | −1.4014841090 | −1.4014840990 | both `< e_∞` |
| 128 | −1.4014840487 | −1.4014840387 | interval contains `e_∞`; `e_hi/L − e_∞ = 2.5e-10` |
| 1024 | −1.4014840487 | −1.4014840387 | same |

`e_hi(1024) = −1435.11965565 > 1024 e_∞ = −1435.11965591`, so the upper bound is above the true
ground energy (by `2.5e-7`, consistent with `V/Δ_true ≈ 1.5e-6/0.41`). The finite-size shifts
`e_∞ − E₀(L)/L ≈ 2.8e-7` (56) and `7e-8` (64) decay by a factor 4 over 8 sites, i.e. `ξ ≈ 5.8`.
The trial energies at 256, 512, 1024 are exact doublings to the stated digits, as expected when
the finite-size term is below `1e-10`. The seed (i) and the 16-site bound (ii) were covered by
review 01 and not rechecked.

## Runs

- `umps_moments_arb.jl FILE 6 8 10 12` for D64 (88 s) and D100 (788 s, 3 threads); outputs fed
  to `review/bruteforce_ring.jl` (D64 2.5 min, D100 7 min, exact): all inside.
- `umps_moments_arb.jl --trial26 56 64 128 256 512 1024`: all exact references inside (26 s).
- `review/norm_scale_check.jl` on D64: plan valid; norm ball off by `2^{NK}` (F2).
- D64 production lengths `56 … 1024` rerun: identical to the stored file (last line of this report).
- Copy of `chain_lean.jl` on both moments files: byte-identical Lean files.
- `lake build RigorousRG`; `#print axioms`.
- Not run: D100 at the production lengths; `--full` on D64/D100.

D64 production rerun (251 s, 2 threads): every decimal bound and every ball string is identical
to `results/spin1_umps_D64_moments.json`, as is `tensor_bits_sha256`.
