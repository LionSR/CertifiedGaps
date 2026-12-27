# CertifiedGaps: what is actually proved in Lean, and what is reusable for rigorous RG

Survey of `code/lean/` (libraries `CertifiedGaps`, `SeedKernel`), `code/leaderboard/` (library
`Leaderboard`) and the Julia core `code/julia/`, written for a project on numerical
renormalization methods that prove theorems (rigorous tensor RG with per-step error bounds; DMRG
output certificates). About 57.6k lines of Lean in 324 files.

Method of this survey: every Lean name below was located in the source by a declaration scan
(`file:line` given); statements were taken from the declaration or its module docstring.
Signatures were read in full for the declarations marked (S). Nothing was built: `lake build`
was not run, so "proved" means "has a proof term in the source with no `sorry`", not "I watched
it compile". See "Not verified" at the end.

Paths are relative to `code/lean/CertifiedGaps/` unless they start with `SeedKernel/`,
`Leaderboard/` or `code/`.

## 0. The one-paragraph picture

The library proves a *criterion* (two finite-size purities imply a uniform gap on all longer even
rings) completely, proves the *transfer-operator input* of that criterion for every
reflection-positive ring completely, and then reduces each model's gap to finite numerical
facts. Those finite facts enter in three different strengths:

1. proved inside the Lean kernel (`decide +kernel`): one model end to end
   (`SeedKernel.Ising.ising_gap`), plus all matrix-product trial-state energy bounds of the
   spin-1 papers and the small entries of the integer trace tables;
2. explicit hypotheses of a `sorry`-free theorem (`HornerTotals`, `BoundaryTotalsLarge`, the
   `Record.Seeded` seed inequalities): true by Julia/compiled evaluation, not by the kernel;
3. `sorry` lemmas (15, all of them seed inequalities; Section 2).

There is no approximation theory of tensor networks in Lean: no SVD, no truncation bound, no
canonical form. The certified MPO truncation machinery exists only in Julia
(`code/julia/src/CertifiedMPO/`, Section 5).

## 1. Module map

### 1.1 The abstract criterion (top level, 5 files, 1.5k lines)

`PurityCriterion.lean` — spectra as `E : (L : ℕ) → ι L → ℝ` over finite nonempty index types.

| name | line | statement |
|---|---|---|
| `partitionFunction`, `thermalPurity`, `spatialPurity` | 304, 309, 313 | `Z_L(β) = ∑ e^{-βE}`, `P_τ = Z_L(2β)/Z_L(β)²`, `P_s = Z_{2n}(β)/Z_n(β)²` |
| `HasMomentForm Z n₀` | 222 | `∃ μ ≥ 0, ∀ even L ≥ n₀, HasSum (μᵢ^L) (Z L)` (countable spectrum allowed) |
| `SpatialMomentBounds Z n₀` (S) | 227 | the three scalar inequalities actually used: `Z_{2n} ≤ Z_n²`; `2(Z_{2n}² − Z_{4n}) ≤ (Z_n² − Z_{2n})²`; `Z_q ≤ Z_p^{q/p}` for even `n₀ ≤ p ≤ q` |
| `HasMomentForm.spatialMomentBounds` | 238 | moment form implies the three inequalities |
| `SpatialMomentBounds.of_tendsto(_hasMomentForm)` | 255, 282 | the inequalities are closed: they pass to limits of approximants (this is how Trotter limits are taken everywhere) |
| `GapGT e c` (S) | 342 | `∃ m₀, ∀ m ≠ m₀, e m₀ + c < e m` (unique ground level and gap `> c`); `GapGT.lt_sub_of_monotone` (346) converts to `E₁ − E₀ > c` |
| `one_sub_squaredPurity_le_squaringDefect` | 120 | squaring lemma: for `p ≥ 0` summable, `1 − s₄/s₂² ≤ f(1 − s₂/s₁²)`, `f(z) = z²/(2(1−z)²)` (`squaringDefect`, 95) |
| `spatialPurity_two_mul`, `thermalPurity_four_mul` | 407, 418 | exact coupling identities between the purities at doubled `n`, `β` |
| `exp_neg_mul_sub_le_of_isMin` (S) | 444 | `e^{-β(E_m − E_{m₀})} ≤ (1 − P_τ)/P_τ` for a lowest level `m₀`, `m ≠ m₀` |
| `gapGT_of_thermalPurity` (S) | 620 | `P_τ(L,β) ≥ 1 − z`, `z < 1`, `e^{βc} z < 1 − z` ⟹ `GapGT (E L) c`. **A gap from one trace ratio; no transfer operator needed.** |
| `doubling_step` | 515 | one step of the unequal-defect recurrence `(s,t) ↦ (f(z(s,t)), f(z(t,s')))`, `z(a,b) = 1 − (1−b)(1−a)²` (`couplingDefect`, 482) |
| `thermalPurity_ge_of_window` | 559 | interpolation to every even `L ∈ [n, 2n]` |
| `gapGT_of_coefficient` (S) | 786 | OpenAI Prop. 4.3: moment bounds above even `n₀ > 0`, `0 < u₀ < 1/6`, `G(u₀) ≤ C`, `Cu₀ < 1`, `C(1−3u₀) > 3`, seeds `P_s(n₀,β₀), P_τ(2n₀,β₀) ≥ 1 − u₀` ⟹ `Δ_L > log(1/(Cu₀))/β₀` for all even `L ≥ n₀` |
| `gapGT_of_seeds`, `gapGT_of_purities` (S) | 872, 886 | the cases `ε₀ ≤ 1/100` (`log(1/(5ε₀))/β₀`) and `0.99` (`log 20/β₀`) |

`Chain.lean` — `gapGT_of_chain` (82, S): the same conclusion `Δ_L > log r / β₀` from a finite
list of defect upper bounds `(s j, t j)`, `j ≤ J`, obeying the exact recurrence, a per-scale rate
condition `r^{2^j} z < 1 − z`, and a hand-over `≤ ε ≤ 1/100` with `r^{2^J}·5ε ≤ 1`.

`ChainCheck.lean` — `ChainCertificate` (27; lists `s t : List ℚ`, `r ε : ℚ`),
`ChainCertificate.Valid` (57; decidable, 66), `gapGT_of_chainCertificate` (94, S). This is the
rational-witness pattern used by every model: Julia finds the chain, Lean decides `Valid`.

`CubeCriterion.lean`, `CubeChain.lean` (namespace `CertifiedGaps.Spacetime`) — the
**three-direction (2+1D) version**, see 4.6.

### 1.2 `Ring/` (9 files, 2.2k lines): ring Hamiltonians, reflection positivity, transfer matrix

- `Ring/Hamiltonian.lean`: `bondOp j k B` (102), `siteOp j A` (107) on `Fin L → d`; `bondOp` is a
  `*`-algebra embedding for `j ≠ k` (`bondOp_mul` 244, `bondOp_one` 261, `bondOp_conjTranspose`
  113); `gibbsTrace H β = Re Tr e^{-βH}` (392); `gibbsTrace_eq_sum` (397): equals `∑ e^{-βEₘ}`
  for Hermitian `H`; `gibbsTrace_conj` (411): unitary invariance; `twistedRingHamiltonian B Bc L`
  (422), `ringHamiltonian` (440), `siteSum` (472).
- `Ring/Model.lean`: `structure RPRing d ι` (81, S): real bond factors `C : ι → Matrix d d ℝ`,
  each symmetric or antisymmetric, real symmetric on-site `o`, internal cell reflection `refl`
  (real symmetric involution commuting with `o`, default `1`); bond `h = −∑ C_α ⊗ (refl C_α refl)`.
  `RPRing.hamiltonian` (131), `.spectrum` (175), `.partitionFunction` (179),
  `hamiltonian_isHermitian` (169), `partitionFunction_eq_sum` (187).
- `Ring/Transfer.lean`: first-order Trotter slice `trotterSlice` (262); `cellTransfer` (322);
  `trace_trotterSlice_pow_eq_trace_transfer` (371, S): `Tr(slice)^M = Tr((FᵀF)^N)` on `2N` cells;
  `exists_posSemidef_transfer` (413, S): for every `M`, `τ ≥ 0` there is a PSD matrix `T`
  (independent of `N`) with `Tr(slice_{2N})^M = Tr T^N` for all `N ≥ 1`.
- `Ring/Gap.lean`: `RPRing.spatialMomentBounds` (80, S): for every `β > 0`,
  `SpatialMomentBounds (fun L ↦ R.partitionFunction L β) 2` — **no hypothesis beyond `RPRing`**.
  `RPRing.gapGT_of_chainCertificate` (113, S): `n₀ ≥ 2` even, valid certificate, two seed
  inequalities ⟹ `GapGT (R.spectrum L) (log r/β₀)` for even `L ≥ n₀`.
- `Ring/Conjugation.lean`: sitewise unitary frames; `eigenvalues_eq_of_conj` (158),
  `RPRing.eigenvalues_eq_spectrum` (188), `conj_twistedRingHamiltonian` (117).
- `Ring/EnergyBound.lean`: lifting one-bond operator inequalities to `aL ≤ H_L ≤ bL`
  (`le_qform_twistedRingHamiltonian` 103, `qform_twistedRingHamiltonian_le` 90, pairs version 140).
- `Ring/Symmetry.lean`, `Ring/SymmetryPhase.lean`: signed/phase permutation symmetries stated
  entrywise over any commutative semiring (`Intertwines` 50, `signedPerm` 85,
  `intertwines_twisted_rotate` 323), so an integer Hamiltonian is checked on integer entries.
- `Ring/Variational.lean`: `exists_eigenvalue_lt_of_re_dotProduct_lt` (31, S): Rayleigh quotient
  `< E` ⟹ some eigenvalue `< E`; `exp_lt_gibbsTrace_of_re_dotProduct_lt` (74, S): then
  `Re Tr e^{-βH} > e^{-βE}`.

### 1.3 `Spectral/` (7 files, 1.6k lines): finite-dimensional spectral estimates over `RCLike`

Written because Mathlib (at the audited commit) had no Courant–Fischer, Weyl or interlacing
(`code/models/lean_seeds/README.md:183-185`). Eigenvalue order is avoided by a counting function.

- `Basic.lean`: `qform A x = Re⟪x, Ax⟫` (40), `nsq x = ‖x‖²` (43), `eigU` (176), `qform_eigU`
  (199), `eigCount hA t = #{i : λᵢ < t}` (232), `sum_nsq_mulVec_single` (164; Frobenius norm as a
  sum of column norms).
- `Counting.lean`: `eigCount_le_of_forall_le_qform` (131; form `≥ t` on a subspace of codimension
  `≤ K` ⟹ `N(t) ≤ K`), `le_eigCount_of_forall_qform_lt` (168), `le_eigCount_of_compression`
  (185; Rayleigh–Ritz with a Gram matrix, no orthonormality), `eigCount_compression_le` (213;
  Cauchy interlacing), `eigCount_le_eigCount_of_qform_le` (253) and
  `eigenvalues₀_le_of_posSemidef` (312) (**Weyl monotonicity** `B ≤ A ⟹ λ_k(B) ≤ λ_k(A)`),
  `exists_eigenvalue_near` (324, S): **residual bound** `∃ i, (λᵢ − θ)²‖x‖² ≤ ‖Ax − θx‖²`.
- `Schur.lean`: `qform_schur_le` (89), `eigCount_le_of_schur` (131, S) and
  `eigCount_le_of_schur_LDL` (153, S): if `H − t ≥ m₀ > 0` on `ker Wᴴ`, a witness `Z` has
  `‖(H−t)Z − WB‖_F² ≤ m₀δ`, and a rational `LDLᵀ` certificate bounds `Zᴴ(H−t)Z − δ` below, then
  `#{λᵢ(H) < t} ≤ #negative pivots`. This is a kernel-checkable **upper bound on the number of
  eigenvalues below a cut**, i.e. a lower bound on `λ_{k+1}`.
- `Inertia.lean`: `LDLCert` (125) with decidable `Factors` (140), `exists_nonneg_subspace` (177),
  `exists_neg_subspace` (188), `le_eigCount_of_compression_LDL` (205).
- `OperatorBounds.lean`: weighted Schur test `abs_qform_le_of_schur` (90); annihilating-polynomial
  bound `eigenvalues_mem_of_prod_eq_zero` (168); `exists_eq_conjTranspose_mul_self` (218).
- `FunctionalCalculus.lean`: `hermFun_*` algebra for `hA.cfc f`, `exp_smul_hermFun` (123),
  `nsq_hermFun_mulVec_le` (58): `‖f(A)v‖ ≤ max|f(λᵢ)| ‖v‖`.
- `TraceBounds.lean`: `sum_le_sum_of_countBelow_le` (54), `sum_le_binned` (121), `binned_le_sum`
  (169): two-sided bounds on `∑ f(λᵢ)` (e.g. `Tr e^{-bH}`) from eigenvalue counts at thresholds;
  `sum_le_sum_of_posSemidef` (214): `H₀ ≤ H ⟹ Tr f(H) ≤ Tr f(H₀)` for antitone `f ≥ 0`;
  `sum_compression_le` (223).

### 1.4 `Transfer/` (36 files incl. `ContinuousKernel/`, 8.0k lines)

Finite Trotter transfer matrices, at every ring length:
- `PiTensor.lean`: `piTensor A = ⨂ᵢ A i` (118), `piTensor_mul` (137), `trace_piTensor` (159),
  `trace_pow_eq_sum_closedPath` (101), `list_prod_ofFn_sum` (47), `dotProduct_list_prod_mulVec`
  (184).
- `MomentForm.lean`: `trace_pow_eq_sum_eigenvalues` (29), `hasMomentForm_of_trace_pow` (39):
  `Z(2N) = Re Tr T^N`, `T` PSD ⟹ `HasMomentForm Z 2`.
- `ProductLimit.lean`: `norm_pow_sub_pow_le` (51): `‖Xᵏ − Yᵏ‖ ≤ k Kᵏ ‖X − Y‖`;
  `tendsto_pow_of_hasDerivAt` (158; Chernoff lemma in a complete normed algebra);
  `tendsto_list_prod_one_add_smul_pow` (184; first-order Lie–Trotter). **Convergence only, no
  rate.**
- `SingleSite.lean`: a symmetric one-label-per-bond step `stepOp` (181) with real symmetric
  transfer matrix `transfer` (209), `transfer_isHermitian` (230), `trace_stepOp_pow` (290):
  `Tr V(τ)^m = ∑_γ D_r(γ)(X^L)(πγ, γ)` at every `L`, odd included, with sign/relabeling twists.
- `SingleSiteLimit.lean`: `hasDerivAt_stepOp` (264), `tendsto_trace_stepOp_pow` (309),
  `eventually_abs_twisted_transfer_sub_le` (319).
- `SpectralForm.lean`: `RPRing.transferEigenvalues` (41),
  `tendsto_sum_transferEigenvalues_pow` (46), `tendsto_spatialPurity` (66),
  `tendsto_thermalPurity` (76): `Z_n(β)` and both purities as `M → ∞` limits of power sums of
  transfer eigenvalues.
- Symmetry sectors: `MatrixLemmas.lean` (`blockOf` 97, `trace_diagonal_mul_pow_eq_sum_blockOf`
  145, `trace_pow_eq_sum_eigenvalues_real` 239), `SingleSiteSectors.lean` (`SignSymmetry` 220,
  `LabelSymmetry` 233), `SingleSiteD2.lean` (`D2Symmetry` 55, `d2Approx` 178),
  `CyclicSectors.lean` (`exists_cyclic_sectors` 133), `SingleSiteA4.lean` (`A4Symmetry` 60,
  `sectorApprox_ion` 123), `SingleSiteLeading.lean` (`avgProj` 223, `isLeadingLine_of_blocks`
  542).
- Open chains in the same transfer matrix: `OpenSingleSite.lean` (`trace_openStep_pow` 214:
  `Tr V^m = ⟨v_L, X^{k+1} v_R⟩`; `tendsto_openStep_pow` 451).
- **Matrix-product trial states**: `MatrixProduct.lean` — `MPS.state` (150), `MPS.transfer A =
  ∑ₛ Aₛ ⊗ Aₛ` (154), `MPS.insertion h A` (159), `sum_state_sq` (278): `⟨ψ|ψ⟩ = Tr Tᴺ`,
  `dotProduct_ringHamiltonian_mulVec` (306): `⟨ψ|H_N|ψ⟩ = N Tr(T^{N−2} O)`,
  `exists_eigenvalue_lt(_int)` (358, 375, S) and `exp_lt_gibbsTrace(_int)` (319, 341, S): for
  integer tensors and a symmetric integer bond, the integer inequality
  `a·Tr(T^{N−2}O) < −b·Tr Tᴺ` gives an eigenvalue of `H_N` below `−(b/a)N` and
  `Z_N(β) > e^{β(b/a)N}`. `OpenMatrixProduct.lean` — the open-chain analogue with end vectors and
  end fields (`openChainHamiltonian` 60, `OpenMPS.exists_eigenvalue_lt` 433).
- Scalar tools: `PolynomialFilter.lean` (`abs_lt_of_filter` 306, `abs_lt_of_filterPoly` 326:
  a cap `|xᵢ| < v` on every member of a real family from finitely many power sums known to
  `±e`, with decidable `CapCheck` 148), `RatioMonotone.lean` (`pow_div_sq_le_of_ratioCheck` 128),
  `BoltzmannMoments.lean`, `ProjectedMoments.lean`.
- Continuous imaginary time (analysis only, no partition-function identity):
  `TimeOrdering.lean` (`volume_timeSimplex` 177, `integral_timeCube_eq_sum_timeSimplex` 214),
  `HistoryShuffle.lean` (`integral_pi_timeSimplex_eq_sum_shuffles` 300),
  `PoissonHistory.lean` (`historyMeasure_univ` 64, `map_eventCount_poissonHistoryMeasure` 121,
  `integral_norm_le_of_eventCount_bound` 226), `ProductPoissonHistory.lean`
  (`hasSum_shuffledIntegral` 387), `HistoryCollision.lean`, `MergedHistory.lean`,
  `SigmaProductMeasurable.lean`; `ContinuousKernel/Basic.lean` (`BoundedKernel` 23, `operator`
  161, `norm_operator_le` 167, `isSelfAdjoint_operator` 215), `ContinuousKernel/HilbertSchmidt.lean`
  (`HasHilbertSchmidtBound` 35, `IsHilbertSchmidt` 40, `HasHilbertSchmidtBound.isCompactOperator`
  161), `ContinuousKernel/Compact.lean` (`hasHilbertSchmidtBound_operator` 99,
  `isCompactOperator_operator` 109), `ContinuousKernel/MatrixBounds.lean`
  (`norm_trace_spinOne_prod_le_three` 64); `SpinOneKernel.lean` (`K` 41, `X` 80,
  `isSelfAdjoint_X` 99, `isCompactOperator_X` 105, `isHilbertSchmidt_X` 131). The docstring of
  `SpinOneKernel.lean` is explicit: "No operator trace, partition-function, moment,
  rotation-sector, or twisted-trace identity is asserted here." The `*Audit.lean` files are
  regression checks and are not imported by the root module.

### 1.5 `Seed/` (13 files, 3.0k lines): from short-ring traces to seed purities

- `Scheme.lean`: `SectorScheme` (82; character table relating twisted traces to sector power
  sums; instances `plain` 105, `d2` 108, `ion` 113), `SectorApprox` (217), `TraceBounds` (259).
- `Certificate.lean`: `TableCertificate` (80) with decidable `Valid` (119);
  `TableCertificate.purities` (178): sector representation + table bounds on shifted traces +
  trial-state bound ⟹ `1 − p ≤ P_s(n₀,β)` and `1 − q ≤ P_τ(2n₀,β)`.
- `Dominant.lean`: `SectorSeed` (41), `exists_dominant` (137), `seed` (166).
- `CappedMass.lean`, `FractionalCappedMass.lean`: `sum_pow_le_capped` (62), `sum_rpow_le_capped`
  (86): `∑ tⱼⁿ ≤ hⁿ + (m−h)ⁿ` for weights in `[0,h]` of mass `m ∈ [h,2h]`.
- `Lift.lean`: `sum_pow_pow_le` (49; power mean), `BoltzmannRep` (77), `BoltzmannRep.lift` (121;
  `Z(lβ₀/j)^j ≤ Z(β₀)^l`), `boltzmann_sq_le_of_dominant` (193).
- `LiftedSeed.lean` (`LiftedSeed` 342, `purities` 544), `Reseed.lean` (`ReseedData` 333,
  `spatial` 494, `thermalPurity_ge_of_dominant` 576), `Limits.lean` (`seed_limit` 42,
  `purities_of_shifted` 82), `Ring.lean` (`RPRing.seeds_of_certificate` 58), `SectorMoment.lean`.
- `VarianceCap.lean` (namespace `CertifiedGaps.VarianceCap`, 54 lines, S): `temple` (16) is a
  **scalar** inequality (`0 < t < gap`, `gap·r ≤ v`, `v ≥ 0` ⟹ `r ≤ v/t`); `timeCap` (23) and
  `spaceCap` (43) turn a two-level variance inequality `(μ−e₀)(e₁−μ) ≤ v` into a cap on one
  Boltzmann/transfer weight. Its docstring says "The spectral and variational inputs are
  explicit": the variance inequality itself is a hypothesis, not derived from an operator.
- `ProjectedLift.lean`: three scalar lemmas (`endpoints` 24, `fractionalGain` 54, `residual` 68).

### 1.6 `Trace/` (12 files, 3.8k lines): rigorous Gibbs traces from integer arithmetic

The pipeline `Tr e^{-bH}` ≈ (integer Horner recursion) with a proved error bound:
- `Poisson.lean`: `poissonWeight` (122), `abs_exp_sub_poisson_le` (176),
  `nsq_exp_sub_poisson_mulVec_le` (349): `‖(e^{m(R−1)} − ∑_{j≤J} pⱼRʲ)v‖` for a Hermitian
  contraction `R`; `exp_mem_Icc_taylor` (316).
- `Horner.lean`: `hornerFloor D s c r J` (60; `X ← ⌊DX/s⌋ + cⱼe_r`), `IsScaledContraction` (105),
  `hornerFloor_error` (247, S): if `D/s` is a contraction and `|cⱼ − aⱼ| ≤ 1`, the integer column
  is within `(J+1)(δ+1)` of `(∑ aⱼRʲ)e_r` in `ℓ²`, `δ ≥ √dim`. **A per-step rounding bound that
  does not grow because the map is a contraction** — the closest thing in the library to a
  "per-step error bound that telescopes".
- `WeightedHorner.lean` (`hornerFloor_error_weighted` 167, `isWeightedContraction_of_similar`
  198), `HornerEisenstein.lean` (`hornerFloorE_error_nsq` 296) and `Eisenstein.lean`
  (`EisensteinInt` 37, a computable `ℤ[ω]`, absent from Mathlib).
- `Frobenius.lean`: `gibbsHalf H b c = exp(−(b/2)(H + c))` (59),
  `gibbsTrace_eq_exp_mul_sum_nsq` (78): `Z = e^{bc}‖F‖_F²`; `gibbsTrace_enclosure` (212, S):
  two-sided rational enclosure of `Tr e^{-bH}` from integer columns `X_ρ` within `E` of `QFe_ρ`,
  orbit weights and an integer `W`; `gibbsTrace_enclosure_of_rep` (269), `_of_intColumns` (295).
  `WeightedFrobenius.lean`: `gibbsTrace_enclosure_weighted` (173).
- `Orbit.lean`, `OrbitConj.lean`: one column per symmetry orbit (`nsq_gibbsHalf_rep` 77,
  `nsq_gibbsHalf_rep_of_norms` 124), unitary and antiunitary signed permutations.
- `PackedLanes.lean` (`pack` 37, `pack_add` 61, `pack_lane` 129, `pack_shiftRight_and` 159,
  `lanes_mem_of_and_eq` 193), `PackedHorner.lean` (`Band` 81, `Params` 313, `step_spec` 593,
  `runCols_spec` 704, `run_numerator` 844, `Band.check_spec` 963), `PackedRealify.lean`
  (`realBand` 130): **proved-correct** big-integer SIMD (many vector lanes in one GMP natural) for
  banded integer matrices, including overflow checks.

### 1.7 `Open/` (10 files, 3.8k lines): open chains

- `Model.lean`: `RPRing.Boundary` (46), `openHamiltonian` (112), `freeBoundary` (96).
- `MomentBounds.lean`: `OpenMomentWitness Z G μ c ρ s` (56), `OpenMomentBounds` (86),
  `OpenMomentBounds.of_hermitian` (223), `.of_tendsto` (286; by compactness of the witness box),
  `leadingRoot Z = inf_N Z(2N)^{1/2N}` (357), `leadingOverlap` (361), `boundaryDefect` (366).
- `Transfer.lean`: `openTransfer` (606) `X = FJ` Hermitian (611),
  `trace_trotterSlice_pow_eq_trace_openTransfer` (620), `trace_openSlice_pow` (657):
  `Tr(slice)^M = ⟨v, X^{n+1} v⟩`.
- `Bounds.lean`: `RPRing.openMomentBounds` (57).
- `Criterion.lean`: `move_one` (207), `move_two` (273), `oddChain_purity` (318),
  `evenChain_purity` (386), `boundaryDefect_le_of_traces` (447), `open_step` (502),
  `gapGT_of_openChain` (667, S): ring seeds at `2N₀, 4N₀`, a boundary-defect seed, an open-chain
  thermal seed and `m ≥ 1` base steps ⟹ `Δ_n > log(1/(10x))/(β₀2^m)` for every `n ≥ 4N₀2^m`.
- `Certificate.lean`: `OpenCertificate` (38) with decidable `Valid` (103),
  `gapGT_of_openCertificate` (165), `_traces` (192), `boundaryFieldCertificate` (217),
  `sharpBoundaryFieldCertificate` (235), `gapGT_of_openSeeds` (265).
- `Gap.lean`: `RPRing.openGapGT_of_certificate` (57), `openGapGT_of_traces` (79),
  `freeGapGT_of_traces` (104). No model with free ends is instantiated.
- `Initialization.lean` (`residual_le_of_bounds` 145, `thermalPurity_ge_of_ground` 267),
  `TwoBoundary.lean` (`IsLeadingLine X ψ e₀ r` 174, `IsLeadingLine.pow_eq` 223: `Xⁿ = e₀ⁿ|ψ⟩⟨ψ| +
  Rⁿ`; `openMomentWitness` 354; `mul_poly_le` 448), `LeadingLimit.lean` (`LeadingWitness` 40,
  `of_tendsto` 77, `eq_zero_or_sign_eq_one` 154).

### 1.8 `ProjectedCriterion/` (9 files, 0.8k lines) and `SpinTwoHeisenberg/` (8 files, 0.6k lines)

A second, different criterion ("Paper V"): a projected and twisted trace `F(N, β)` compared on
successive length and temperature scales by a maximum principle. Terse files with no long
docstrings. `ProjectedCriterion.projectedGap` (`Criterion.lean:129`, S): given `Projected F`
(`Criterion.lean:51`; trace representations, bulk limit) and `F 256 72 ≤ 1.068`,
`F 256 32 ≤ 1.36`, and a `Detected` hypothesis for every even `L ≥ 512`, conclude
`1/100 < E₁ L − E₀ L`. `SpinTwoHeisenberg.gapFromTrials` (`SpinTwoHeisenberg/Gap.lean:46`, S):
`GapGT (spectrum L) (1/100)` for even `L ≥ 512`, **conditional** on `bulk`, two numerical trial
bounds, `laws : Projected (F a)` and `physical : … Weights …`. These hypotheses are substantial
analytic statements, not finite numerics; `code/models/spin2/README.md` says "No gap
certificate". Proved unconditionally for spin 2: the A₄ symmetry (`Symmetry.lean:71
spinTwoA4`), `SectorTransfer.exists_ion_approx` (36), the basis bridge (`SzBridge.lean`).

### 1.9 `Heisenberg/` (25 files, 8.6k lines): the spin-1 chain

- `Hamiltonian.lean`, `Gap.lean` (`ThermalMPOInputs` 59, `gapGT_of_inputs` 77), `SzBridge.lean`,
  `SectorTransfer.lean` (`spinOneD2` 110, `exists_sector_approx` 130), `SectorTransferC.lean`
  (`spinOneA4` 165, `exists_ion_approx` 174), `EnergyBound.lean`
  (`le_qform_rotTwistedHamiltonian` 265, `qform_rotTwistedHamiltonian_le` 275:
  `−3L/2 ≤ H_L(R) ≤ L`).
- `Main.lean`: `spatialMomentBounds` (53, proved), `chain36_stepsValid` (154),
  `seeds2304_of_seeds36` (159), then the headline theorems that depend on `sorry` seeds:
  `spin_one_heisenberg_gap` (200; even `L ≥ 2304`, `log 20/784`),
  `spin_one_heisenberg_gap_sixty` (132; even `L ≥ 60`, `(4/105)log(80/79)`),
  `_sixty_chain` (138), `_thirtysix` (240; even `L ≥ 36`, `log(1.05882)/(49/4)`).
  Their `sorry`-free forms are `gapGT_sixty_of_seeds` (78), `gapGT_thirtysix_of_seeds` (225).
- Seeds from tables: `TraceTable.lean`, `Seed36.lean` (`seed36` 62, `seed36_valid` 90,
  `seed36_of_table_mps` 188, `gap_thirtysix_of_table_mps` 199), `Seed60.lean`
  (`seed60_of_inputs` 180), `Reseed120.lean` (`ringPurities120_of_table` 261), `TrialBound.lean`
  (`exp_lt_partitionFunctionZ_of_mps_700741` 148).
- Tables from integers: `ThermalTable.lean` (`hornerTotal` 154, `HornerTotals` 172 — a `Prop`
  stating that the Lean-defined integer recursion reproduces 18 printed integers;
  `thermalColumn_error` 347; `traceTable_of_hornerTotals`), `ThermalTable60.lean`
  (`HornerTotals60` 171), `ThermalPacked.lean` (`packedHornerTotal` 735,
  `hornerTotal_eq_of_packed`), `ThermalPacked60.lean`, `WordBand.lean`.
- Open chain: `OpenChain.lean` (`BoundaryFieldInputs` 179, `gapGT_of_boundaryFieldInputs` 244,
  `_sharp` 257; `sorry`-dependent `spin_one_boundary_field_gap` 319 etc.), `BoundaryInit.lean`,
  `BoundaryInitTable.lean` (`ThermalCore` 45), `BoundaryLeading.lean` (`thermalCore_of_tables`
  758), `BoundaryTraces.lean` (`BoundaryTraceTable` 156), `BoundaryData.lean` (`BoundaryTotals`
  126), `BoundaryThermal.lean` (`energy_bounds` 200, `matrixD_similar` 826),
  `OpenTrialBound.lean` (`exists_oppositeFieldSpectrum_lt_of_openMPS` 104).

### 1.10 `Local/` (9 files) and `Models/` (10 files)

`Local/`: exact local matrices and their identities — `Pauli`, `SpinHalf` (`P` 25),
`SpinHalfRotation` (`rot_conj_Pc` 64), `SpinOne` (`G` 81, `exchange` 100, `szBasis` 138),
`SpinOneRotation` (`PreservesCross` 77, `conj_rotExchange` 102), `SpinTwo*`, `CellSwap`
(`cellSwap` 25).

`Models/`: seven models, each `model : RPRing …`, a list `points` with a `ChainCertificate` per
point, `points_valid` (by `decide`), `seeds` (**`sorry`**), `gap`. `*Physical.lean` files prove the
unitary equivalence with the unrotated Hamiltonian (`physical_gap`). Files:
`SpinOneLargeD` (also `partitionFunction_zero` 76: `D = 0` is the Heisenberg ring),
`SpinOneDimerized`, `HeisenbergLadder(+Physical)`, `StaggeredHeisenberg(+Physical)`,
`DimerizedHeisenberg(+Physical)`, `TwoLegIsing`, `IsingLongitudinal` (30 grid points).

### 1.11 `SeedKernel/` (68 files, 6.3k lines)

- `Packed.lean` (Std only): lanes in one `Nat` (`lane` 16, `repunit` 19, `move` 25, `Signed` 29,
  `dot` 67, `gram` 74, `reverseFast` 88). `PackingProofs.lean`: `radixPack_extract` (24),
  `pack_eq_radixPack` (42). `Obligations.lean`: `DotCorrect`, `ReverseCorrect`,
  `FastReverseCorrect`, `FloorCorrect` are **definitions of propositions, not axioms and not
  proved**; nothing assumes them.
- `Spin1/`: packed `hApply`, `filterApply`, `moments`, `ritzCheck` (`Spin1/Packed.lean`);
  `h6_ritz_witness`, `h8_ritz_witness`, `h10_ritz_witness` (`Spin1/H{6,8,10}.lean`) are kernel
  facts about integers, explicitly "NOT a theorem about ordered physical eigenvalues" (the
  packing/spectral bridge is the open `Spin1/Obligations.lean`); `Counting.lean:
  weyl_counting_one` takes Weyl as a premise.
- `Ising/`: `Checker.lean` (`checkVectors` 31, `classicalCount` 39), `Packed.lean`,
  `Generated.lean` (witnesses + `check6`, `check12`, `anchor6`, `anchor12`, `direct6`),
  `Chunked.lean`, `GeneratedChunks.lean` (64 chunks + `direct12_chunked`),
  `ChunkCoverage.lean` (`allChunks12_eq_range` by `rfl`, `direct12_canonical`),
  `NegativeChecks.lean`, `Hamiltonian.lean` (`hamiltonian_mulVec_apply` 88, `re_quadratic_ge`
  105), `Bridge.lean` (`encode` 45, `applyH_encode` 117, `residualSq_eq` 139), `Seed.lean`
  (`LowSpectrum` 38, `lowSpectrum6` 261, `lowSpectrum12` 287, `seed_spatial` 339, `seed_thermal`
  374, `first_point_seed` 414, **`ising_gap` 440**, S: `GapGT ((IsingLongitudinal.model (1/4)
  (1/20)).spectrum L) (log 13480/(97/4))` for even `L ≥ 6`, no hypotheses).
- `Heisenberg/`: `TrialRecipe.lean` (`trialA`, bond dimension 26, built from 23 integers),
  `TrialData.lean` (generated), `TrialLinear.lean` (`lmulB_spec` 377: Kronecker-substitution
  matrix product proved equal to the schoolbook product; `radix_eq_zero` 480),
  `TrialSparse.lean`, `TrialIntertwiner.lean`, `TrialReduction.lean`
  (`trace_eq_of_intertwiner` 39), `TrialPowers.lean` (`blockTraces_spec` 105),
  `TrialChecks*.lean`, `TrialBlocks.lean`, `Trial.lean` (**`trial_check_72` 104,
  `trial_check_120` 112**: `500000·Tr(T^{N−2}O) < −700741·Tr T^N`), `OpenTrial*.lean`
  (`oppositeField_trial_34/78/142/240`), `Seed36.lean` (`gap_of_table` 40), `Seed60.lean`,
  `Reseed120.lean`, `ThermalTraces.lean` (`packedHornerTotal_four_zero/one` 32/36,
  `HornerTotalsLarge` 46), `BoundaryTraces.lean` (nine `quotient_*` 28-36,
  `BoundaryTotalsLarge` 39), `Integers.lean` (S; the `sorry`-free headline theorems:
  `gap_of_hornerTotals` 54, `gap_log_twenty_of_hornerTotals` 60, `gap_sixty_of_hornerTotals60`
  78, `boundaryFieldInputs_of_integers` 113, `spin_one_boundary_field_gap_of_integers` 127,
  `…_of_hornerTotalsLarge` variants).
- `Audit.lean`: `#print axioms` for 72 declarations; `Bench/` (15 files), `Eval/` (3 files,
  `#guard`, not proofs).

### 1.12 `code/leaderboard/Leaderboard/` (99 files, 15.1k lines)

- `Record.lean` (S): `UniformGap` (even `L ≥ L₀`, `GapGT (spectrum L) (log r/β)`), `SeedBounds`,
  `Record.Unconditional`, `Record.Seeded` (the gap **as an implication from the two seed
  inequalities**), `Record.SeededOn`, `Record.TwoSeeded`, `Seeded.unconditional`, `Seeded.congr`.
- `RPRing.lean`: `Record.Seeded.of_chain`, `RPRing.seeded`. `TwoSeeded.lean`:
  `Record.TwoSeeded.of_chain` (bridge seed covering `n₁ ≤ L < n₀`).
- `OddSeed/`: `Moment.lean` (`HasMomentFormAll` 43, `hasMomentFormAll_of_trace_pow` 133),
  `Criterion.lean` (`gapGT_of_chainCertificate_all` 342: the criterion at odd `n₀` when the
  transfer operator is PSD), `Dimerized.lean` (`hasSpatialMomentBoundsAll` 628 for the dimerized
  spin-1 chain, `−1 ≤ δ ≤ 1`), `Record.lean` (`RPRing.seededAll`).
- `Models/` (25 files): further `RPRing` instances with their RP factorizations and frame
  changes proved (XXZ/XYZ chains and ladders, BLBQ, Potts 3 and 5, cluster chain, frustrated
  ladders, spin-1 ladder, three-leg Ising with `spatialTransfer_posSemidef`
  `Models/ThreeLegIsing.lean:370` and `hasSpatialMomentBoundsAll` 473).
- `Chains/` (35 files, generated by `code/tools/leaderboard/lean_chains.jl`): one
  `ChainCertificate` and one `…_valid` (by `decide +kernel`) per record.
- `Records/` (35 files): a textual count gives 358 `Record.Seeded`, 2 `Record.SeededOn`,
  2 `Record.TwoSeeded`, 1 `Record.Unconditional`
  (`Records/IsingLongitudinal.lean:18`, `g_1_4_h_1_20`). So **one record is unconditional in
  Lean; all others are implications from seed inequalities** whose truth rests on the Julia
  certificates. `Records/SpinOneHeisenberg.lean`: `heisenberg`, `temperature_lifting`
  (the `Δ_L > 0.0729`, `L ≥ 36` result of the paper is this `TwoSeeded` record), `small_seed`,
  `partial_spectra`.
- `Audit/Main.lean`: `leaderboard_audit` executable; reads record numerals by kernel reduction
  and rejects axioms outside `propext`, `Classical.choice`, `Quot.sound`.

No `sorry` occurs in `code/leaderboard/`.

## 2. `sorry`, `axiom`, `native_decide`

`grep -rnE '\bsorry\b|^\s*axiom\b|native_decide'` over both trees:

- **`axiom` declarations: none.**
- **`native_decide`: none used** (the string appears only in comments). Kernel computations use
  `decide +kernel` or `decide`.
- **`sorry`: 15, all in `code/lean/CertifiedGaps/`, all finite seed inequalities.**

| location | lemma | statement | gates |
|---|---|---|---|
| `Heisenberg/Main.lean:123` | `seed60_spatial` | `P_s(60, 105/4) ≥ 7/8` | `spin_one_heisenberg_gap_sixty(_chain)` |
| `Heisenberg/Main.lean:127` | `seed60_thermal` | `P_τ(120, 105/4) ≥ 7/8` | same |
| `Heisenberg/Main.lean:176` | `seed36_spatial` | `1 − P_s(36, 49/4) ≤ 0.047916` | `spin_one_heisenberg_gap`, `_thirtysix`, `seed_spatial`, `seed_thermal`, `thermalMPOInputs` |
| `Heisenberg/Main.lean:181` | `seed36_thermal` | `1 − P_τ(72, 49/4) ≤ 0.181521` | same |
| `Heisenberg/OpenChain.lean:299` | `seed_ring_spatial` | `P_s(120, 49) ≥ 0.948` | `spin_one_boundary_field_gap(_sharp)`, `spin_one_opposite_field_gap(_sharp)` |
| `Heisenberg/OpenChain.lean:303` | `seed_ring_thermal` | `P_τ(240, 49) ≥ 0.948` | same |
| `Heisenberg/OpenChain.lean:309` | `seed_boundary` | `boundaryDefect … 142 ≤ 0.14` | same |
| `Heisenberg/OpenChain.lean:313` | `seed_open_thermal` | opposite-field `P_τ(240, 49) ≥ 0.79` | same |
| `Models/SpinOneLargeD.lean:128` | `seeds` | both seeds at every point | `SpinOneLargeD.gap` |
| `Models/SpinOneDimerized.lean:79` | `seeds` | idem | `.gap` |
| `Models/HeisenbergLadder.lean:86` | `seeds` | idem | `.gap`, `HeisenbergLadderPhysical.physical_gap` |
| `Models/StaggeredHeisenberg.lean:104` | `seeds` | idem | `.gap`, `…Physical.physical_gap` |
| `Models/DimerizedHeisenberg.lean:97` | `seeds` | idem | `.gap`, `…Physical.physical_gap` |
| `Models/TwoLegIsing.lean:70` | `seeds` | idem | `.gap` |
| `Models/IsingLongitudinal.lean:274` | `seeds` | idem, 30 points | `IsingLongitudinal.gap` (not `SeedKernel.Ising.ising_gap`, which proves point 0 independently) |

All eight spin-1 `sorry`s have `sorry`-free replacements in `SeedKernel/Heisenberg/` whose
hypotheses are `HornerTotals` / `HornerTotals60` / `BoundaryTotalsLarge`
(`SeedKernel/Heisenberg/Integers.lean:41-42` explains why the `sorry`s stay: import direction).

Unproved-but-not-assumed: the `Prop`-valued obligations in `SeedKernel/Obligations.lean` and
`SeedKernel/Spin1/Obligations.lean`. Conditional theorems with heavy hypotheses:
`ProjectedCriterion.projectedGap`, `SpinTwoHeisenberg.gapFromTrials`,
`Spacetime.gapGT_of_cube_chain`.

## 3. How finite certified computation enters Lean

There are four channels.

**(a) Rational certificates decided by the kernel.** A structure of rational lists with a
`Decidable` validity predicate, and a theorem "valid certificate ⟹ analytic conclusion":
`ChainCertificate` (`ChainCheck.lean:27`), `OpenCertificate` (`Open/Certificate.lean:38`),
`TableCertificate` (`Seed/Certificate.lean:80`), `SectorSeed` (`Seed/Dominant.lean:41`),
`LiftedSeed`, `ReseedData`, `LDLCert` (`Spectral/Inertia.lean:125`), `PolynomialFilter.CapCheck`,
`RatioCheck`. Julia only *searches*; e.g. `code/tools/leaderboard/lean_chains.jl` writes
`Leaderboard/Chains/<Model>.lean` (14 doublings, 8 significant digits) and
`code/lean/scripts/open_certificate.jl` finds `sharpBoundaryFieldCertificate`. Cost: trivial.

**(b) Eigenpair witnesses decided by the kernel (the Ising seed).** Witness format
(`SeedKernel/Ising/Generated.lean`, generated by `code/models/lean_seeds/`): each approximate
eigenvector of `A = 20H` is **one `Nat` literal**, entries packed in 56-bit lanes with bias
`2^54` and fixed-point scale `S = 2^52` (`Checker.lean:9-12`); each eigenvalue is one `Int`.
The kernel checks (`checkVectors`, `Checker.lean:31`): `|vᵢ·vᵢ − S²| ≤ 10⁻¹²S²`,
`|v₁·v₂| ≤ 10⁻¹²S²`, `∑‖SAvᵢ − λᵢvᵢ‖² ≤ 10⁻¹⁸S⁴`, separations, and a count of classical
configurations below a cutoff (`classicalCount`). For `n = 12` (dimension 4096) the direct check
is split into 64 chunk theorems, each stating the five partial sums as literals
(`GeneratedChunks.lean`), tied to a canonical enumeration by `rfl` (`ChunkCoverage.lean`) so a
repeated or omitted chunk fails. Negative tests reject corrupted witnesses
(`NegativeChecks.lean`). Lean then proves, in order: the integer sums are the Mathlib
quantities for `IsingLongitudinal.model (1/4) (1/20)` (`Bridge.lean`); residual ⟹ an eigenvalue
within `r` (`Spectral.exists_eigenvalue_near`); quadratic form `≥` classical energy `− gL`
plus the count ⟹ at most two eigenvalues below the anchor
(`Spectral.eigCount_le_card_of_vanishing`); hence `LowSpectrum`; hence two-sided bounds on `Z`
and both purities (`Seed.lean:305-374`). This is a complete worked example of
"floating-point eigensolver output ⟹ kernel-checked two-sided spectral statement".

**(c) Exact integer tensor-network contractions decided by the kernel (trial states).**
`trial_check_72/120`: traces of powers of the 676×676 doubled transfer matrix of a bond-dimension
26 integer MPS, reduced by a kernel-checked integer intertwiner (`TW = WB`, `OW = WC`, `VW = c·1`,
each checked on a single radix vector) to eleven SU(2)×swap blocks of size ≤ 32, then repeated
squaring with one big-integer multiplication per matrix entry (`lmulB`). Generated data are
"untrusted input" (`TrialData.lean` header); every identity is rechecked.

**(d) Integer recursions too large for the kernel, kept as named hypotheses.**
`HornerTotals` etc. are `Prop`s about Lean-defined functions. The kernel does `n = 4`
(`ThermalTraces.lean`); compiled `#guard` (`SeedKernel/Eval/`) confirms the rest but "proves
nothing and no declaration depends on it".

**Kernel capacity** (measured numbers from the source; machine: Apple M5 unless stated):

| computation | size | time / memory | source |
|---|---|---|---|
| one packed matvec + dot, 128-bit lanes, spin-1 ring `n = 6, 8` | `3⁶, 3⁸` lanes | 0.5 s | `code/models/lean_seeds/results/spin1_kernel/benchmarks.tsv` |
| same, `n = 10` | 59 049 lanes | 1.3 s, 1.1 GB | idem |
| same, `n = 12` (`Bench12`) | 531 441 lanes (68 Mbit naturals) | 26 s, 3.9 GB; 9.6 s with hoisted masks (`Fast12`) | idem |
| power-filter Ritz witnesses `H₆, H₈, H₁₀` | degree 24/32/16 filters | not individually reported | `SeedKernel/Spin1/H*.lean` |
| Poisson–Horner trace, spin-1 ring `n = 4`, 13 columns × 81 words, 192 steps | | ~11 s per entry, peak ~7 GB (3 GB is the import) on a laptop | `SeedKernel/Heisenberg/ThermalTraces.lean:22-28` |
| open chains `n = 2, 3, 4` (`3ⁿ` columns) | | 0.5 s, 2–3 s, 10–12 s | `SeedKernel/Heisenberg/BoundaryTraces.lean:20-23` |
| open chain `n = 5` | 243 columns | ~10 GB and 30 min: **not done** | idem |
| naive Chebyshev-filter seed at spin-1 `n = 12` | | estimated 80–97 kernel hours | `code/models/lean_seeds/README.md:163-164` |
| whole `SeedKernel` from clean with Mathlib cached | | 3–5 min, peak ~7 GB | `code/models/lean_seeds/README.md:276-279` |

The stated bottleneck is memory: "the kernel keeps every intermediate packed row until the end of
a declaration". The design rule stated in `TrialLinear.lean:28-31`: the kernel evaluates `Nat`
literals with GMP but pays a large fixed cost per reduction step (more for `Int`), so pack a
whole vector into one natural. Practical ceiling today: a few 10⁵–10⁶ numbers per big-integer
step, a few hundred steps per declaration.

**Julia interval/rational certificates ⟶ Lean hypotheses.** They are *not* imported as proofs.
`GapCertificates.certify_gap` stores `(n₀, β₀, εₛ, εₜ)` as exact rational strings
(`code/julia/src/GapCertificates.jl`). The Lean statement then quantifies over exactly those
rationals: either as a `sorry` lemma `seeds` (`Models/*.lean`) or as the antecedent of
`Record.Seeded` (`Leaderboard/Record.lean`). Consistency is enforced outside Lean:
`GapCertificates.lean_points` parses the Lean `points` list and `check_point` fails if the stored
defects exceed the Lean literals; `code/tools/leaderboard/check_records.jl` compares
`home_page/_data/records.yml` with certificates and the audit JSON. The trust boundary is
therefore: Lean proves `seeds ⟹ gap`; Julia (IEEE binary64 + BLAS rounding model, or exact
arithmetic) proves `seeds`.

## 4. Reusable infrastructure for rigorous RG / DMRG certificates

### 4.1 What exists

| need | what the library has | where |
|---|---|---|
| Tensor products of local operators | `piTensor`, `bondOp`, `siteOp`, Kronecker lemmas, sitewise conjugation | `Transfer/PiTensor.lean`, `Ring/Hamiltonian.lean`, `Ring/Conjugation.lean` |
| Traces of powers ⟷ eigenvalue power sums | `trace_pow_eq_sum_eigenvalues(_real)`, `trace_pow_eq_sum_closedPath`, `hasMomentForm_of_trace_pow` | `Transfer/MomentForm.lean`, `MatrixLemmas.lean`, `PiTensor.lean` |
| Gap from trace bounds | `gapGT_of_thermalPurity` (one ratio `Z(2β)/Z(β)²`), `exp_neg_mul_sub_le_of_isMin`; the whole doubling criterion | `PurityCriterion.lean:620, 444` |
| Leading eigenvalue isolated from the rest | `IsLeadingLine`, `pow_eq`, `SectorSeed.exists_dominant`, `Reseed.exists_gt_of_purity`, `PolynomialFilter.abs_lt_of_filter` (eigenvalue caps from finitely many moments) | `Open/TwoBoundary.lean:174`, `Seed/Dominant.lean:137`, `Seed/Reseed.lean:287`, `Transfer/PolynomialFilter.lean:306` |
| Transfer matrix of a Trotterized chain, PSD / Hermitian | `exists_posSemidef_transfer`, `SingleSite.transfer_isHermitian`, `openTransfer_isHermitian` | `Ring/Transfer.lean:413`, `Transfer/SingleSite.lean:230`, `Open/Transfer.lean:611` |
| Trotter limit | Chernoff lemma, Lie–Trotter product formula (qualitative) | `Transfer/ProductLimit.lean` |
| Passing closed inequalities to limits | `SpatialMomentBounds.of_tendsto`, `OpenMomentBounds.of_tendsto`, `LeadingWitness.of_tendsto`, `Seed.seed_limit` | resp. files |
| Matrix exponential | `gibbsTrace`, `gibbsTrace_eq_sum`, `exp_smul_hermFun`, `gibbsHalf` and `Fᴴ F` identity, truncated-Poisson approximation of `e^{m(R−1)}` with explicit tail, Taylor enclosure of `exp` | `Ring/Hamiltonian.lean:392`, `Spectral/FunctionalCalculus.lean:123`, `Trace/Frobenius.lean:59-86`, `Trace/Poisson.lean` |
| Operator-norm / quadratic-form bounds | `le_qform_*`, weighted Schur test, annihilating polynomial, `nsq_hermFun_mulVec_le`, bond ⟶ ring lifting | `Spectral/OperatorBounds.lean`, `Ring/EnergyBound.lean` |
| Hilbert–Schmidt | finite: `frobSq`, `sum_nsq_mulVec_single`, `re_dotProduct_sq_le`; infinite-dim: `HasHilbertSchmidtBound`, HS ⟹ compact, kernel operators on `L²` | `Spectral/Schur.lean:38`, `Spectral/Basic.lean:164`, `Transfer/ContinuousKernel/` |
| Perturbation / comparison | Weyl monotonicity in counting form and for `eigenvalues₀`; Cauchy interlacing; residual bound; Schur-complement count with `LDLᵀ` certificate; `norm_pow_sub_pow_le` | `Spectral/Counting.lean`, `Spectral/Schur.lean`, `Transfer/ProductLimit.lean:51` |
| Positivity | PSD transfer, `OddSeed` all-length moment form, entrywise-nonnegative construction for the three-leg Ising ladder | `Ring/Transfer.lean`, `Leaderboard/OddSeed/`, `Leaderboard/Models/ThreeLegIsing.lean` |
| Variational **upper** bound on `E₀` from a trial vector / an MPS | `exists_eigenvalue_lt_of_re_dotProduct_lt`; `MPS.exists_eigenvalue_lt_int`, `OpenMPS.exists_eigenvalue_lt` (integer tensors; periodic and open; bond + end-field Hamiltonians) | `Ring/Variational.lean:31`, `Transfer/MatrixProduct.lean:375`, `Transfer/OpenMatrixProduct.lean:433` |
| **Lower** bound on eigenvalues | counting by subspace/compression (`eigCount_le_*`), comparison with a classical diagonal (`eigCount_le_card_of_vanishing`), bond-pair energy bounds `H_L ≥ (a/2)L` | `Spectral/Counting.lean:131-159`, `Spectral/Schur.lean`, `Ring/EnergyBound.lean:140` |
| Two-sided eigenvalue enclosure from an approximate eigenpair | residual bound + counting anchor, end to end for one model | `SeedKernel/Ising/Seed.lean` |
| Open chains | full theory with boundary terms built from bond factors; free ends allowed in the criterion | `Open/` |
| Kernel-speed integer linear algebra with proofs | packed lanes, banded Horner, Kronecker-substitution matrix products, radix identity testing | `Trace/Packed*.lean`, `SeedKernel/Heisenberg/TrialLinear.lean` |
| Error bound for an iterated rounded linear map | `hornerFloor_error` and weighted/Eisenstein variants | `Trace/Horner.lean:247` |

### 4.2 `Spectral`

A self-contained finite-dimensional min–max toolkit over `RCLike` (Section 1.3). For DMRG
certificates the directly usable pieces are `exists_eigenvalue_near` (distance from a Ritz value
to the spectrum), `le_eigCount_of_compression` (Ritz values bound eigenvalues from above without
orthonormality), and `eigCount_le_of_schur_LDL` (a certified count below a cut).

### 4.3 `Local`

Only exact local matrices and identities (Section 1.10). Nothing generic about local
Hamiltonians, locality, Lieb–Robinson, or frustration-freeness.

### 4.4 `ProjectedCriterion`

A scalar maximum-principle argument over a grid of scales `(Nᵢ, βⱼ)` for a "projected and twisted
trace" (Section 1.8), used only for the conditional spin-2 theorem. It is not a projector/
truncation theory and has nothing to do with projecting onto a renormalized subspace.

### 4.5 Open chains

Section 1.7. Reusable abstractions: `OpenMomentWitness` (leading modulus `μ`, overlap `c`, ratio
`ρ`, sign `s`) and `boundaryDefect`, which express "one transfer eigenvector dominates the
boundary pairing" through finitely many closed inequalities between traces.

### 4.6 `CubeCriterion` / `CubeChain`: yes, this is the 2+1D criterion

`CubeData` (`CubeCriterion.lean:29`, S) is a positive function `Z : ℕ → ℕ → ℕ → ℝ` indexed by
the numbers of doublings in two spatial directions and in imaginary time, with the three
purities `px, py, pt ≤ 1` and the single-direction squaring inequality in each direction as
**structure fields (hypotheses)**. `gapGT_of_cube_seeds` (139, S): with `WindowInput D E n₀ β₀`
(134; the interpolation inequality linking `cube D j j j` to the thermal purity of square tori,
also a hypothesis), `ε ≤ 1/1000` and one seed, every even square side `L ≥ n₀` has
`Δ > log(1/(25ε))/β₀`. `gapGT_of_cube_chain` (`CubeChain.lean:116`, S) is the unequal-defect
chain version. **No model instantiates `CubeData`** (a grep finds the name only in these two
files): the transfer-operator inequalities for a 2D lattice are not proved in Lean.
`code/models/square_tfim/README.md:145-149` says the Julia chains "have not been imported as Lean
witnesses. This is not an end-to-end Lean proof". Background: `paper/thermal-mpo-gap-2plus1d.tex`.

### 4.7 What conspicuously does not exist in Lean

- **No singular value decomposition**, no Schmidt decomposition, no Eckart–Young, no truncation
  error bound of any kind, no isometries beyond `Spectral.nsq_conjTranspose_mulVec`
  (`Spectral/Basic.lean:158-159`). A search for `singularValue|svd|isometr|renormaliz|entangle`
  finds only that one comment and an unrelated word in `Trace/Poisson.lean:175`.
- **MPS only as exact integer trial states.** No real/complex MPS type, no canonical form, no
  gauge freedom, no MPO type, no MPS overlap or fidelity bound, no injectivity/parent
  Hamiltonian, no bond-dimension truncation. The periodic MPS has one translation-invariant
  tensor; the open one adds two end vectors.
- **No Temple / Weinstein / Kato / Lehmann eigenvalue bound for operators.** `VarianceCap.temple`
  is a three-line scalar lemma whose variance hypothesis is supplied by the caller. The only
  operator-level two-sided statement is residual + counting (`exists_eigenvalue_near` plus
  `eigCount_le_*`).
- **No distance-to-ground-state bound** (no Davis–Kahan, no `sin Θ`, no overlap bound from
  energy and gap). `IsLeadingLine` assumes the eigenvector.
- **No Weyl inequality in norm form** (`|λ_k(A) − λ_k(B)| ≤ ‖A − B‖`) as a named theorem; only
  the Loewner-monotone form. It follows from `eigCount_le_eigCount_of_qform_le` but is not
  stated. No Ostrowski, no Bauer–Fike, no Gershgorin.
- **No Trotter error rate**: the product formula is a limit statement; every use passes closed
  inequalities to the limit instead of bounding the Trotter error.
- **No 2D classical statistical mechanics**: no Ising/vertex-model transfer matrix as such, no
  Onsager, no corner transfer matrix, no TRG/HOTRG/TNR, no coarse-graining map, no fixed-point
  or contraction-mapping argument on tensors. The only "RG-like" object is the scalar doubling
  recurrence `(s,t) ↦ (f(z(s,t)), …)` for purity defects, whose basin and quadratic convergence
  are proved (`doubling`, `coefficientDefect`, `gapGT_of_chain`). The quantum-to-classical
  mapping appears only as Trotter slices contracted into transfer matrices.
- **No interval arithmetic library in Lean**: bounds are rationals compared by `decide`, plus
  ad hoc `exp` Taylor enclosures (`Trace/Poisson.lean:316`, `BoundaryThermal.lean:759`).
- **No infinite-volume statement**: all gap theorems are uniform over finite even rings (or long
  open chains); no thermodynamic limit, no GNS, no correlation-decay theorem.
- No cluster/polymer expansion, no Perron–Frobenius, no Birkhoff contraction (listed as ideas in
  `AGENTS.md`, not formalized).

## 5. Toolchain and the Julia side

**Lean.** `lean-toolchain`: `leanprover/lean4:v4.36.0-rc1` (root and `code/lean/`). Mathlib rev
`807d3836b165983210ee2ecf3cd28f239436949c` (`lakefile.toml`, `lake-manifest.json`; identical in
`code/lean/lakefile.toml`). Other dependency: `checkdecls`. Libraries: `CertifiedGaps`,
`SeedKernel` (roots `SeedKernel`, `SeedKernel.Audit`), `Leaderboard`; opt-in `SeedKernelBench`,
`SeedKernelEval`; executable `leaderboard_audit`. Options: `autoImplicit = false`. Discrepancy
to be aware of: the kernel benchmarks were recorded with `v4.35.0-rc3`
(`benchmarks.tsv` header) and the Mathlib audit in `code/models/lean_seeds/README.md:183` names
commit `c55e6e78`, neither of which is the pinned version.

**Julia** (`code/julia/`, Julia 1.12; `IntervalArithmetic` 1, `Nemo` 0.57, `KrylovKit` 0.10,
`ITensors` 0.9.32 / `ITensorMPS` 0.4.2 as weak dependencies).

- `VerifiedSpectra` (`src/VerifiedSpectra.jl`, 628 lines) — **rigorous, under a stated
  floating-point model.** `verified_eigen(M; matrix_error)` (line 79): LAPACK eigenpairs of the
  Float64 center of an interval block; residual `R = MX − XΛ` and Gram defect `G = X†X − I`
  computed in Float64 with a priori `γ_K` rounding bounds (round-to-nearest, any summation order,
  FMA, gradual underflow constant `2⁻¹⁰²¹`); then Weyl + Ostrowski, or the polar factor of `X`,
  give one exact rational radius `r` such that every true sorted eigenvalue lies within `r` of
  the computed one. `verified_ring_spectrum`: all charge/momentum/parity blocks with exact
  multiplicities; `log_partition_enclosure` in interval arithmetic. Trusted base: IEEE binary64
  semantics of BLAS/LAPACK `gemm`-type products (not of the eigensolver, whose output is only a
  candidate) and `IntervalArithmetic`. Limited to complete spectra, roughly `2¹⁶` states per
  ring after symmetry reduction (`code/julia/README.md`). This is the same mathematics as
  `Spectral.exists_eigenvalue_near` + counting in Lean, but with full-spectrum index matching.
- `RitzBounds` (`src/RitzBounds.jl`, 320 lines) — **rigorous one-sided.** Rayleigh–Ritz upper
  bounds on the lowest eigenvalues of large sparse blocks from arbitrary (Lanczos) vectors, with
  the same rounding model; gives rigorous lower bounds on `log Z`. The eigensolver is never
  trusted. Directly relevant to certifying DMRG energies from above.
- `CertifiedMPO` (`src/CertifiedMPO/`, 2.9k lines, moved from the spin-2 study) — **rigorous
  per-step MPO truncation bounds, in Julia only.** Cores are `Array{Rational{BigInt},4}`;
  floating-point SVDs and optimizers "only propose candidates, and every accepted bound is
  replayed in exact or outward-rounded arithmetic" (`CertifiedMPO.jl:4-6`). Contents:
  `Norms` (operator and Hilbert–Schmidt norm witnesses via gauges and interval Cholesky
  acceptance, `local_norm_upper`, `verify_gram_bound`), `Squaring` (`square_candidate` 107:
  left-to-right SVD compression of `B²` with an exact residual certificate;
  `verify_square_certificate` 278; `projection_error_upper` 71; Gram-flow error propagation
  `propagate_gram_errors` 608), `Products` (certified zip-up compression of `A·B`,
  `verify_product` 163), `OperatorError` (`telescoping_error` 155: operator-norm error of a
  compressed square/product as `∑ⱼ prefix·residualⱼ·tail`; `operator_error_certificate` 172;
  `verify_operator_error` 219, a replay "without an optimizer"), `SchattenBridge` (operator
  error + trace moment ⟹ Schatten-p trace bound), `AdjointTrace` (conditional trace enclosure),
  `PositiveBounds` (exact entrywise majorants `M ≤ UV`), `PolynomialBounds` (Taylor thermal
  majorants `Q(K) ≥ e^{-δK}`), `MPOAlgebra` (exact sums/products/exact compression),
  `ChargeBlocks` (exact U(1) block structure), `GaugeSearch` (numerical proposals only).
  Status: the arithmetic is exact/Arb; several outputs are labeled "conditional". Its only
  consumer is `code/models/spin2`, whose README says "No gap certificate. The stored
  certificates bound finite-ring ground energies." None of it is connected to Lean. For a
  rigorous-RG project this is the nearest existing prototype of "truncate, bound the truncation
  in operator norm, telescope".
- `Purification` + `ext/CertifiedGapsITensorsExt.jl` (33 + 53 lines) — **not rigorous.**
  `purified_log_partition`: TEBD-style second-order evolution of an MPO purification with
  `cutoff`/`maxdim` truncation in ITensors, `log Z = n log d + 2∑ log(norm growth)`. The module
  docstring: "This is a numerical control, never a certificate."
- Also: `Recurrence` (interval `certified_gap_bound`, exact `rational_gap_chain`; rigorous),
  `RingModels` (exact rational models, exact RP certificates via explicit factors or rational
  `LDL†`; rigorous), `GapCertificates` (pipeline; rigorous under the `VerifiedSpectra` model),
  `Exclusions` (rigorous negative results), `ExactArithmetic` (outward-rounded rational
  enclosures), `Seeds` (screening + a rigorous interval step), `ExactDiagonalization`,
  `ReflectionPositivity.rp_test`, `Models` (floating-point screening only).

## 6. Suggested entry points for the new project

1. DMRG energy from above, in Lean: generalize `MPS.exists_eigenvalue_lt_int`
   (`Transfer/MatrixProduct.lean`) from integer translation-invariant tensors to rational
   site-dependent tensors; the contraction lemmas (`dotProduct_piTensor_mulVec`,
   `dotProduct_bondOp_mulVec`) are already site-local. Kernel evaluation pattern:
   `SeedKernel/Heisenberg/Trial*.lean`.
2. Energy from below / gap of a finite system: the Ising pattern
   (`SeedKernel/Ising/Seed.lean`): residual bound + a counting anchor. The anchor is the hard
   part; `Spectral/Schur.lean` (`eigCount_le_of_schur_LDL`) is the general-purpose candidate and
   has no model instance yet.
3. Per-step RG error bounds: nothing to reuse in Lean beyond `norm_pow_sub_pow_le`,
   `hornerFloor_error` (as a template for "contraction ⟹ errors add") and the Hilbert–Schmidt /
   Frobenius lemmas. The Julia `CertifiedMPO.OperatorError.telescoping_error` is the statement to
   formalize; SVD/Eckart–Young would have to come from Mathlib or be avoided by a
   residual-certificate formulation (as `CertifiedMPO.Squaring` already does: it certifies
   `‖B² − compressed‖` from an exact residual, never from singular values).
4. Gap from traces: `gapGT_of_thermalPurity` needs only an upper bound on
   `1 − Z(2β)/Z(β)²`; any certified contraction of `Z` (TRG-style) with two-sided error bounds
   plugs in directly.

## 7. Not verified

- Nothing was compiled; no `#print axioms` output was observed. The absence of `sorry` in a
  theorem's dependency cone is inferred from the grep in Section 2 and from the docstrings and
  import structure, not from an axiom audit. In particular the claim that the
  `SeedKernel/Heisenberg/Integers.lean` theorems avoid the `Main.lean`/`OpenChain.lean`
  `sorry`s rests on that file's docstring and on `SeedKernel/Audit.lean` listing them.
- Declarations marked (S) had their signatures read; the others are reported from the module
  docstring plus a check that the name is declared at the given line. Proof bodies were not
  read, with the exception of short ones quoted in the source excerpts.
- The record counts in 1.12 are textual counts of `Record.Seeded` etc. in
  `Leaderboard/Records` and `Leaderboard/OddSeed`, so they may be off by a few (docstring
  mentions, helper lemmas). `home_page/_data/lean_records.json` (the audit output) is not in the
  checkout.
- Kernel timings are quoted from comments, `benchmarks.tsv` and the `lean_seeds` README; none
  was re-measured, and they refer to an earlier toolchain.
- `ProjectedCriterion/` and `SpinTwoHeisenberg/` have minimal documentation; the description of
  their hypotheses follows `projectedGap`, `gapFromTrials` and `code/models/spin2/README.md`.
  I did not work out what `Projected`, `Weights` and `Detected` require in detail.
- The `Leaderboard/Models/` files were sampled (three-leg Ising, Potts 5, cluster chain), not
  all read.
- The rigor claims for the Julia modules are those of their docstrings and of
  `code/julia/README.md`; the code was read only at the places cited. No Julia test or checker
  was run.
