# Adversarial review 01: spin-1 ground-state certificate chain (`code/rigorous-rg`)

Date 2026-12-27, branch `claude/rigorous-rg` at `2544c71`. Scope: `RigorousRG/*.lean`,
`scripts/cw_certify_spin1.jl`, `scripts/trial_moments_exact.jl`, `scripts/certificate_chain.jl`,
`results/`, and the claims of `code/rigorous-rg/README.md`. No existing file was edited.

**Verdict.** No mathematical error, no vacuity, and no `sorry` in the dependency cone was found.
The Lean statements say what their docstrings say, and every number I recomputed matched. The
problems are in the README (wording stronger or staler than the theorems) and in provenance.
They are listed by severity; the checks that passed follow.

## Problems

### P1 (medium). The README table reads as one theorem per row from (i)–(iii); Lean has no such theorem

`README.md:68-79` says "Lean proves: if (i) the seed, (ii) the 16-site bound, and (iii) a vector
`ψ` on `L` sites has the stated bounds, then" the row for `L`. In `SpinOneTrial.lean`:

- `certified_64` (line 107) takes `h56 : ∀ m, -78.485975 ≤ spectrum 56 m` as a hypothesis;
  `certified_128 … certified_1024` (lines 115–145) take `h64 : ∀ m, -89.698244 ≤ spectrum 64 m`.
- These are discharged only by `lower_56` (needs `TrialBounds 56 ψ₅₆ …`) and `lower_64` (needs
  `TrialBounds 64 ψ₆₄ …`), with different vectors.

So the row `L = 64` needs trial bounds at 56 and 64, and each row `L ≥ 128` needs trial bounds at
56, 64 and `L`: three vectors, not one. The composition is a one-line application, but no
composed theorem with only (i), (ii), (iii) as hypotheses exists in the library. Either add the
composed statements or restate (iii) as "trial bounds at 56, 64 and `L`".

### P2 (medium). For `L ≥ 128` the tabulated lower bound on `E₀(L)` is weaker than what the hypotheses give without any trial state

`certificate_chain.jl` output (command below): at `N = 128` the a priori bound is
`2·(−89.698244) = −179.396488`, the certificate's "new lower bound" is `−179.396633`; likewise
`−358.792976` vs `−358.793954` (256), `−717.585952` vs `−717.591114` (512), `−1435.171904` vs
`−1435.200504` (1024). The Lean theorems and the README table (`README.md:74-77`) state the
weaker number. The column "`E₀(L)` lower" for these rows is therefore not a result of the
variance certificate; monotonicity alone (`mul_le_spectrum` from `h64`) is sharper. The new
content at `L ≥ 128` is only the weight bound. The table should carry `(L/64)·(−89.698244)` or
say so. (The script prints the sharper value in its own column "E0 lower bound"; the Lean
constants were taken from the "steps" line.)

### P3 (medium). The key inequality is Temple's inequality; the README presents it as an "Observation" without the name

`README.md:26-31`. `E − σ²/(Δ − t) ≤ E₀` is Temple's bound `E₀ ≥ E − σ²/(E₁ᵇ − E)` with
`E₁ᵇ = ℓ + Δ` (then `E₁ᵇ − E ≥ Δ − t`); the weight bound is its standard companion. The project's
own survey states this (`supplementary/rigorous-rg/survey/literature.md:440-446`, marked
"UNVERIFIED (memory)") and lists Kull–Schuch–Dive–Navascués (2212.03014) as existing
tensor-network lower bounds on ground energies (`literature.md:411`). The README section "Where
the literature stands" mentions neither. What is plausibly new is the combination (a uniform
certified gap as the `E₁` bound, plus reflection-positive monotonicity for the branch selection),
not the inequality. The sentence "No published pipeline turns the output of an ordinary DMRG run
… into a theorem" (`README.md:19-21`) rests on a search the survey itself calls incomplete; it
should be worded as "we found none".

### P4 (medium). "DMRG output" is not what is certified, and the kernel-checked part is the implication only

- The vector is the hand-built bond-dimension-26 integer MPS of the upstream certificate
  (`trial_moments_exact.jl:16-39`, identical to `code/models/spin1/src/trials.jl:2-24`), not the
  output of a DMRG run. The heading "a certified gap makes DMRG output a theorem"
  (`README.md:24`) is a plan for this instance.
- All three hypotheses are outside Lean. The README says so for (ii) and (iii), but for (ii) it
  names only the basis change as missing (`README.md:86-88`). Also missing: `CollatzWielandt.lean`
  is not imported by `SpinOneTrial.lean` and no lemma turns `le_quadratic_complex` into
  `∀ m, a ≤ hH.eigenvalues m`; the script header's "(Lean: `…le_quadratic`)"
  (`cw_certify_spin1.jl:8`) suggests a link that does not exist. Conversely the basis change *is*
  already formalized: `CertifiedGaps.SpinOneHeisenberg.conj_hamiltonian`
  (`code/lean/CertifiedGaps/Heisenberg/SzBridge.lean:138`) gives
  `(szFrame L)ᴴ * hamiltonian L * szFrame L = hamiltonianZ L`, and `exchangeZ` (line 52) is the
  bond the scripts use. What remains unformalized is the sublattice rotation and the eigenvalue
  step.

### P5 (low). Stale and inconsistent README text

- `README.md:33-37`: the input table still lists branch selection and `E, σ²` as "plan"; the
  status section below says both are computed.
- `README.md:63-66`: "The certificate bootstraps along doubling: `E₀(2N) ≥ 2E₀(N)` turns the
  enclosure at `N` into the branch selection at `2N`". The Lean chain does not do this: 128, 256,
  512, 1024 all start from 64 (and by P2 the enclosure at `N ≥ 128` would not help).
- `README.md:55`: budget "`ℓ = 4E₀(16)` at `N = 64`"; the Lean chain is 16 → 56 → 64.
- `README.md:118-121` (Layout) omits `scripts/` and `results/`.

### P6 (low). Provenance of the stored results

- `results/cw_spin1_n16.log` is a bare stdout capture: no source hash, Julia/package versions,
  thread count or command. `results/spin1_trial_moments.json` has no source hashes or run
  metadata, carries `Float64` fields beside the exact integers, and lacks the `definition` key
  that the current script writes (`trial_moments_exact.jl:119-121`), so it was written by an
  earlier version of the script. Repository rules ask for `Results.write_result`, `source_sha256`
  and `run_metadata`, and for results under `data/`.
- The decimal constants in `SpinOneTrial.lean` are typed by hand from the output of
  `certificate_chain.jl`; nothing checks them against the JSON automatically (they do match, see
  C6).
- `cw_certify_spin1.jl` does not check that `searchsortedfirst` found the requested state
  (lines 53, 56). The sectors are closed under the moves, so this is not a bug, but a wrong index
  would go unnoticed; an assertion costs nothing.
- The 16-site certificate takes longer than the 10 minutes allowed here on this machine; I
  reproduced only the sector `m = 0` (C3).

### P7 (note). `RigorousRG.SpinOne` imports a file with `sorry`s

`RigorousRG/SpinOne.lean:7` imports `CertifiedGaps.Heisenberg.Main`, which has four `sorry`s
(lines 123, 127, 176, 181: the seeds). They are not in the cone of any theorem reviewed (C1), but
a build log of `RigorousRG` shows the `sorry` warnings of that file.

## Checks that passed

### C1. Axioms (item 1)

`lake env lean` on a scratch file with `#print axioms`:

```
certified_56, certified_64, certified_128, certified_256, certified_512, certified_1024,
lower_64, energy_per_site_lower, gapGT_three_twentieths,
CollatzWielandt.le_quadratic_complex, CertifiedGaps.RPRing.mul_le_spectrum,
CertifiedGaps.SpinOneHeisenberg.hasSpatialMomentBounds
  → [propext, Classical.choice, Quot.sound]
```

No `sorryAx`. `grep sorry` over `code/rigorous-rg` returns nothing.

### C2. Lean statements (item 1)

- `GapGT e c := ∃ m₀, ∀ m ≠ m₀, e m₀ + c < e m` (strict, nondegenerate ground level). Used
  correctly: `certificate` weakens it to `≤`, and `gapGT_three_twentieths` uses `.mono` with
  `3/20 ≤ log(22.864973)/(667/32)` (numerically `0.150146`).
- `eigWeight hH ψ m = ‖((eigU hH)ᴴ *ᵥ ψ) m‖²` with `eigU = hH.eigenvectorUnitary`: the squared
  modulus of the overlap with the `m`-th eigenvector of Mathlib's eigenbasis, whose eigenvalue is
  `hH.eigenvalues m` (`sum_eigWeight`, `sum_eigWeight_mul`, `sum_eigWeight_mul_sq`).
  `spectrum L` is `(hamiltonian_isHermitian L).eigenvalues`, the same indexing.
- `Certified L ψ lower upper w`: there is a minimizer `m₀` of `spectrum L` with
  `lower ≤ E₀ ≤ upper` and `‖ψ‖² − eigWeight ψ m₀ ≤ w ‖ψ‖²`. This is what the README claims.
  Uniqueness of the ground state is not part of `Certified`; it follows from the seed.
- No hypothesis is unsatisfiable as far as the numerics show: `E₀(16) ≈ −22.4468073 > −22.446808`
  (margin `7·10⁻⁷`); the trial bounds are the exact moments rounded outward (C6); the seed is the
  stored certificate (`code/models/blbq_lifted_seed/README.md:72`: `εₛ = 0.008382363290 ≤
  83823633e-10`, `ε_τ = 0.016132176178 ≤ 16132177e-9`).
- `SeedBounds` in `SpinOneTrial.lean` is `Leaderboard.SeedBounds`
  (`code/leaderboard/Leaderboard/Record.lean:42`), the hypothesis of the record `partial_spectra`.

### C3. Collatz–Wielandt script (item 2a)

- Sublattice rotation: `∏_{j odd} exp(iπ S^z_j)` maps `S^±_j → −S^±_j` on odd sites; on an even
  ring every bond joins the two sublattices, so `H' = Σ S^zS^z − ½(S⁺S⁻ + S⁻S⁺)`. The script
  asserts `iseven(n)`.
- Matrix elements: for spin 1, `S^±|m⟩ = √2 |m ± 1⟩`, so `½ S⁺_j S⁻_k` has entry `1`; the script
  uses `−1` off the diagonal and `m_j m_k` on it. Same integers as Lean `exchangeZ`.
- `Int128`: `V ≤ 2⁹⁶`, `|W| ≤ 3n·2⁹⁶ < 2¹⁰³` for `n < 32`, `B < 2²⁰`, `|a| < 2²⁶`: all products
  below `2¹²³`. Correct.
- Sectors: `H'` commutes with `S^z_tot` and with the spin flip, which maps the sector `m` to `−m`
  and positive vectors to positive vectors. The script asserts that the dimensions sum to `3ⁿ`.
  A positive vector on each sector is a positive vector on the whole space, and the
  Collatz–Wielandt inequality is entrywise, so the full-space statement follows (irreducibility
  is not needed).
- Independent ground energies (`kron` of spin matrices, standard basis, no rotation; dense
  `eigvals` for `n = 8`, Lanczos on the full `3¹²` space for `n = 12`):

  ```
  n=8 dense: E0 = -11.336956077897  E1 = -10.743400823522
  n=12 Lanczos: E0 = -16.869556139478  E0/n = -1.405796344956   (README: -1.4057963450)
  ```

  The script is sharp against them:
  `cw_certify_spin1.jl 8 -11336957` → CERTIFIED; `8 -11336956` → error (as it must, since
  `−11.336956 > E₀`); `12 -16869557` → CERTIFIED.
- `n = 16`: rerun with a 570 s limit printed `sector |m| = 0: dim 5196627, violations 0`
  (matching the stored log) before the limit. The other sectors were not rerun.

### C4. Trial moments (item 2b)

Formula: `H² = Σ_{i,j} h_i h_j`; `N` terms `i = j`; `2N` ordered neighbor pairs, each equal to
`⟨h₁₂h₂₃⟩` for a real state; for each `i`, `N − 3` disjoint bonds, the sum of which is the
upper-right block of `[[T, E_h],[0, T]]^{N−3} = Σ_{a+b=N−4} T^a E_h T^b`. Correct for `N ≥ 4`.

Brute force (full vector `ψ(s) = Tr(A_{s₁}⋯A_{s_N})`, full `H` applied in `BigInt`, own code for
`H`; only the definition of `A` is shared) for `N = 4, 5, 6, 7, 8`: `⟨ψ|ψ⟩`, `⟨ψ|H|ψ⟩`,
`⟨ψ|H²|ψ⟩` equal the script's integers digit for digit in all five cases.

Rerun of the script for `N = 56, 64, 1024` (7 min): the three integers equal those stored in
`results/spin1_trial_moments.json`.

### C5. Hamiltonian conventions (item 2d)

Lean `hamiltonian L = ringHamiltonian SpinOne.exchange L`, `exchange = Σ_α S^α ⊗ S^α`, no
prefactor. `SzBridge.conj_hamiltonian` conjugates it by the product unitary `szFrame L` to
`hamiltonianZ L`, whose bond `exchangeZ` has diagonal `m₁m₂` and off-diagonal `1`: the operator
of both scripts. For `L = 2` the Lean ring is the double bond `2 S₀·S₁`; only `p = 16, 56, 64`
occur, so this is irrelevant.

### C6. Chain constants (item 2c)

`julia --project=code/julia code/rigorous-rg/scripts/certificate_chain.jl`:

```
56 | -78.48300990 | -78.48300989 | 0.0004359335 | 0.080819 | -78.485975 | 0.002965 | 0.01977
    steps: (0.080819, -78.489312) (0.006303, -78.486044) (0.003035, -78.485977) (0.002968, -78.485975)
64 | -89.69485729 | -89.69485728 | 0.0004964121 | 0.003400 | -89.698244 | 0.003387 | 0.02258
128 | -179.38970947 | -179.38970946 | 0.0009915583 | 0.006779 | -179.396488 | … | 0.04616   step → -179.396633
256 | -358.77941893 | -358.77941892 | 0.0019831166 | 0.013558 | -358.792976 | … | 0.09690   step → -358.793954
512 | -717.55883785 | -717.55883784 | 0.0039662331 | 0.027115 | -717.585952 | … | 0.21518   step → -717.591114
1024 | -1435.11767570 | -1435.11767569 | 0.0079324662 | 0.054229 | -1435.171904 | … | 0.55219 step → -1435.200504
```

Every `e_lo`, `e_hi`, `V`, `t`, lower bound and weight in `SpinOneTrial.lean` and in the README
table equals these (with the remark of P2 on which lower bound was chosen). The Lean `var`
hypothesis `‖Hψ‖²‖ψ‖² − ⟨H⟩² ≤ V‖ψ‖⁴` is the script's `h2/nrm − (eN/nrm)² ≤ V`.

### C7. Monotonicity for `q` not a multiple of `p` (item 3)

Legitimate. `SpatialMomentBounds.le_rpow` is `Z_q ≤ Z_p^{q/p}` for even `n₀ ≤ p ≤ q` with a real
exponent; it comes from `hasSum_pow_le_rpow` (`code/lean/CertifiedGaps/PurityCriterion.lean:189`),
the monotonicity of `ℓ^p` norms of the moduli of the transfer-operator eigenvalues, which needs
no divisibility. `mul_le_spectrum_of_le_rpow` (`EnergyMonotone.lean:29`) takes `β → ∞` correctly:
from `e^{−βE_q} ≤ (N e^{−βa})^{q/p}` it gets `β(ca − E_q) ≤ c log N` and contradicts it at
`β = (c log N + 1)/(ca − E_q)`. `hasSpatialMomentBounds : HasSpatialMomentBounds spectrum 2` is
`sorry`-free (C1).

### C8. `energy_per_site_lower`

`−78.485975/56 = −1.40153527 ≥ −1.4015353`; statement and docstring agree. It needs the trial
bounds at 56 only.
