# Survey of TNLean for rigorous RG and rigorous DMRG

Read-only survey of `/home/user/tnlean` at commit `266d2f2a` (December 28, 2026). Nothing there
was modified and nothing was built. All paths below are relative to `/home/user/tnlean` unless
they start with `/`.

**How far this was checked.** Statements quoted here were read in the Lean sources. "Proved" means
that the declaration is a `theorem` whose file, and every file of the library, contains no `sorry`,
`axiom` or `native_decide` by text search. No build was run, `.lake/` does not exist in the
checkout, and the companion library QICLean is not on this machine, so (a) kernel acceptance and
the axiom list of each theorem are taken from the repository's own records, and (b) every
declaration that lives in QICLean (namespaces `ManyBody`, `Submodule`, `Entropy`, `Kraus`,
`ClusterExpansion`, `ContinuousLinearMap`) is known only by its name, its use in TNLean and the
docstrings and audit notes that cite it. See "Not verified" at the end.

## 0. The short answer

- TNLean is not only MPS classification. About 190,000 of its 1.08 million lines are area laws and
  the *rigorous RG / ground-state algorithm* literature: Hastings 2007, AKLV 2013, LVV 2013 and
  ALVV 2016 ("Rigorous RG algorithms and area laws for low energy eigenstates in 1D") are
  formalized, with the algorithms stated as query programs with a success probability and a
  declared cost.
- The 2D area law is *not* Anshu–Arad–Gosset. It is the OpenAI manuscript *A two-dimensional area
  law from a global spectral gap* (September 24, 2026): unique ground state with a global gap, no
  frustration-freeness and no local gap, on arbitrary finite subsets of the square lattice.
- Nothing exists on tensor RG for 2D classical models (TRG, HOTRG, TNR, corner transfer
  matrices), on the 2D Ising critical point, or on a posteriori certificates for a numerically
  given MPS (Temple, Weinstein, Kato, Davis–Kahan). The words DMRG, TRG, TEBD, HOSVD,
  Eckart–Young, Davis–Kahan, Lanczos and Courant–Fischer do not occur in `TNLean/`.

## 1. Directory map

3,831 Lean files and 1,079,354 lines under `TNLean/` (`find … | xargs cat | wc -l`). The root
`TNLean.lean` (3,835 lines) imports every module except `TNLean/Archive/`.

| Area | Lines | Files | Content |
|---|---:|---:|---|
| `TNLean/MPS/` | 741,635 | 2,542 | One-dimensional theory, split below. |
| `TNLean/PEPS/` | 310,404 | 1,168 | Two-dimensional theory, split below. |
| `TNLean/QCA/` | 12,326 | 47 | Quasi-local algebras, support algebras, Margolus form, 1D quantum cellular automata. |
| `TNLean/Network/` | 7,397 | 27 | Contractions on multigraphs with edge-dependent alphabets (`DependentBond/`), party networks, the distributed operator contraction and its sampled approximation (used by the PEPS approximation theorem). |
| `TNLean/Algebra/` | 6,750 | 41 | Small tensor-network-facing algebra: cut rank, trace powers, `TruncationSpectralComparison`, `ProjectedSchrodinger`, cohomology, a query-program monad. |
| `TNLean/Archive/`, `Tactic/` | 825 | 5 | Retired routes; two tactics. |

`TNLean/MPS/`:

| Subdirectory | Lines | Content |
|---|---:|---|
| `AreaLaw/` | 129,968 | **The part that matters here.** `Entropy/` and `Approximation/` (the repository's own 1D area law and MPS approximation), `ProjectorFactorization/` (Hastings 2007 with Lieb–Robinson), `ChebyshevAGSP/` (AKLV 2013), `GroundStateAlgorithm/` (LVV 2013, 24,661 lines), `LowEnergyAlgorithm/` (ALVV 2016, 59,162 lines), `ViableSet/`, `LocalSolution/` (Hastings 2005 hierarchy), `MixedProjector/`, `FilteredWires/`, `SweepPreparation/`, `EntropyScaling/` (Schuch–Wolf–Verstraete–Cirac 2008), `RingEntropy.lean`. |
| `Examples/` | 125,750 | AKLT, GHZ, cluster, Majumdar–Ghosh, PVBS (gap theorems), Kitaev chain, Ising and Kramers–Wannier *as MPO symmetry / fusion-category examples*, CZX, Fibonacci, and counterexamples. |
| `MPU/` | 100,977 | Matrix product unitaries: standard form, fundamental theorem, index, circuits. |
| `Symmetry/` | 98,701 | On-site and virtual symmetries, `H²` invariants, SPT paths, string order, MPO symmetry algebras. |
| `ParentHamiltonian/` | 53,809 | Parent Hamiltonians, ground spaces, martingale and long-range gap proofs, uncle Hamiltonians, deformations. |
| `FundamentalTheorem/` | 49,106 | Single-block, multi-block (BNT), periodic and fixed-length fundamental theorems. |
| `Preparation/` | 41,950 | Sequential and log-depth circuit preparation; isometry trees and a ring MERA. |
| `CanonicalForm/` | 38,114 | Canonical forms, bases of normal tensors, open-boundary canonical form. |
| `Operator/` | 35,823 | `MPOTensor`, boundaries, fusion, density operators. |
| `MPDO/`, `RFP/` | 33,834 | Matrix product density operators; renormalization fixed points in the Cirac–Pérez-García–Schuch–Verstraete sense (exact blocking fixed points, zero correlation length). |
| `Tensor/`, `Transfer/` | 33,556 | `MPTensor`, words, gauges, blocking, varying-bond open chains, `SequentialTruncation`; transfer maps, primitivity, spectra, correlations. |

`TNLean/PEPS/`:

| Subdirectory | Lines | Content |
|---|---:|---|
| `AreaLaw/` | 60,594 | The 2D area law (collar scanner, amplification, safe rectangles), a direct frustration-free route, a ferromagnet/word-record side development. |
| `Injectivity/` | 54,692 | Injective, `G`-injective, semi-regular and normal PEPS; anyon and flux sectors. |
| `ParentHamiltonian/` | 53,696 | PEPS parent Hamiltonians, ground spaces, reblocking. |
| `Approximation/` | 51,021 | Polynomial-bond PEPS approximation of gapped square-grid ground states. |
| `Examples/` | 34,190 | Toric code, quantum doubles, CZX, RVB, AKLT, cluster, classical Gibbs weights as a PEPS. |
| `FundamentalTheorem/` | 28,517 | Gauge uniqueness of injective and normal PEPS. |
| `Graph/`, `Tensor/` | 27,694 | Graphs, tori, holonomy; the PEPS `Tensor` structure and its contraction. |

Other top-level directories:

- `blueprint/` (312,490 lines of TeX): the mathematical companion text with `\lean{}` links.
- `docs/`: conventions, `glossary.md` (5,551 lines), 331 paper-gap notes under
  `docs/paper-gaps/`, dated audits under `docs/audits/`, campaign boards under `docs/campaign/`,
  `open_problems.md`, `new-results/`.
- `verification/`: Mathlib-only "Comparator" challenge statements with separate solutions (1D area
  law, MPS and PEPS fundamental theorems, PVBS) and a statement-only 2D area-law challenge.
- `Papers/`: TeX sources of 16 cited papers. `Notes/main.tex`: 135 lines, mostly a preamble.

## 2. Proof integrity

Text search over `TNLean/**/*.lean`:

| Pattern | Hits in `TNLean/` | Hits in `verification/` |
|---|---:|---|
| `sorry` | 0 | 12, all intentional: the `Challenge.lean` files state a theorem with `sorry`, and the matching `Solution.lean` proves it (no solution exists for `area-law-2d`) |
| `axiom ` declarations | 0 | 0 |
| `native_decide` | 0 | 0 |
| `sorryAx`, `opaque`, `unsafe`, `implemented_by`, `@[extern]` | 0 | not searched |
| `admit` as a tactic | 0 (48 hits are the English verb in docstrings) | — |

So no directory of the library carries a `sorry`, a declared axiom or `native_decide`, and no
headline theorem can depend on one inside TNLean. What the repository itself records about axioms:

- `verification/area-law/comparator.json` permits only `propext`, `Quot.sound`,
  `Classical.choice` for `hastings_area_law`; `verification/area-law/README.md` (last paragraph)
  records a sandboxed Comparator run accepting the solution on December 22, 2026 with Lean
  `v4.37.0-rc2` — one toolchain behind the current pin.
- `verification/area-law/formalization.yaml` lists `sorry_count: 0` and review status
  `unchecked` (no person other than the author has reviewed the correspondence with the source).
- `docs/ci-automation.md:8-9`: the nightly workflow runs `lake build`, the area-law comparison and
  `checkdecls`. A pull request compiles only the changed modules, so `main` "can be red for up to
  a day" (`docs/ci-automation.md:31-33`).

The absence of `sorry` does not mean every result is unconditional. Three patterns to watch:

1. **Hypotheses that are the hard part.** `TNLean/PEPS/AreaLaw/Ferromagnet/IsingComparison.lean`
   states that "the comparison with a zero-field reference and its exponential two-point estimate
   are external inputs". `TNLean/MPS/AreaLaw/LocalSolution/HierarchyApproximation.lean` keeps
   Hastings' local residual bound (his equation `low`) as an input.
2. **Declared costs.** Running times of LVV and ALVV are bounds on the declared cost of oracle
   queries, not on an implementation (`docs/paper-gaps/alvv16_cost_model.tex`,
   `TNLean/MPS/AreaLaw/GroundStateAlgorithm/QueryProgram/TheoremOne.lean:27-30`).
3. **Corrected statements.** Many source statements were found false and replaced. For ALVV the
   audit counts 69 assertions proved, 12 narrower, 9 missing, 19 false and corrected, 7 imprecise
   (`docs/audits/2026-12-25_alvv_assertions.md`, summary table).

## 3. Headline theorems

Common setting for the area laws: `q` is the local dimension, terms are Hermitian with operator
norm at most `J` and range `R`, `IsGapped H E₀ Δ` and
`groundSpace H E₀ = Submodule.span ℂ {Ω}` say that `Ω` is the unique ground vector with gap `Δ`,
and `ManyBody.regionEntropy Ω A` is the von Neumann entropy (natural logarithm) of the reduced
state on `A`. All are finite-volume statements with constants chosen before the system size.

### 3.1 One-dimensional area laws

| Lean name | File:line | Statement | Status |
|---|---|---|---|
| `TNLean.MPS.AreaLaw.chainAreaLaw` | `TNLean/MPS/AreaLaw/Entropy/AreaLaw.lean:278` | For `q ≥ 1`, `J ≥ 0`, `Δ > 0`, with `C = chainAreaLawConst q R * (1 + J/Δ)`: every chain length `L`, every range-`R` interaction, every unique gapped ground vector and **every subset** `A` satisfy `S(A) ≤ C · |∂A|`. | Proved. The route is the repository's own note (no Lieb–Robinson, no AGSP); the constant is explicit and linear in `J/Δ`. |
| `TNLean.MPS.AreaLaw.domainAreaLaw` | `TNLean/MPS/AreaLaw/Entropy/LogarithmicAreaLaw.lean:145` | The same on any finite `Λ ⊂ ℤ`. | Proved. |
| `TNLean.MPS.AreaLaw.Hastings.exists_regionEntropy_prefix_le` | `TNLean/MPS/AreaLaw/ProjectorFactorization/AreaLaw.lean:254` | Hastings 2007, eq. (entbd): for range `R` there is `K ≥ 0` such that every prefix `[0, i)` has entropy at most `areaLawBound (6ζ) (max (K ζ³) 1) q`, `ζ = lemmaOneEndpointLength R J ΔE`. Uses Lieb–Robinson bounds and the approximate factorization of the ground projector. | Proved, with documented corrections of constants (`docs/paper-gaps/hastings07_*.tex`). This is the theorem behind the Comparator-checked `hastings_area_law` (`verification/area-law/Solution.lean`). |
| `TNLean.MPS.AreaLaw.exists_aklv_physical_entropy_bound` | `TNLean/MPS/AreaLaw/ChebyshevAGSP/SharpMPSApproximation.lean:447` | AKLV 2013, Theorem 6.2: one universal `C`; nearest-neighbour terms `0 ≤ hⱼ ≤ 1`, unique ground vector with gap `g`, `μ + g` in the spectrum; every cut has entropy at most `C/g · (1 + log q + log(1/g))³`. Frustrated chains included. Chebyshev AGSP of a truncated Hamiltonian. | Proved, with one extra `log(1/g)` relative to the printed `Õ(log³ d/ε)`. |
| `exists_aklv_frustrationFree_physical_entropy_bound`, `exists_aklv_frustrationFree_sequential_mps_approximation` | `TNLean/MPS/AreaLaw/ChebyshevAGSP/FrustrationFree/FrustrationFreeMPSApproximation.lean:400`, `:330` | AKLV Theorem 4.3 and the Section 7 MPS approximation for frustration-free chains. | Proved; the bond bound has a `log log n` the paper omits (`docs/paper-gaps/aklv13_frustration_free_mps_rate.tex`). Statements not read in full. |
| `TNLean.MPS.AreaLaw.exists_physical_dg_interval_entropy_bound` and `…_designated_isOpenMPS_approximation` | `…/LowEnergyAlgorithm/DegenerateGround/PhysicalDGViability.lean:435`, `PhysicalDGSharpApproximation.lean:178` | ALVV 2016 Theorem 4.9 (degenerate ground space of dimension `r` with gap `γ`): entropy `≤ ln r + Õ(log³ d/γ)` and MPS approximation. | Proved with `γ` entering as `min(γ, 1)` (audit, "narrower: gap"). Statements not read in full. |
| `exists_uniform_bandwidth_low_density_regional_entropy` and siblings | `…/LowEnergyAlgorithm/` | ALVV Theorem 4.11 (low density of states, no gap). | Proved per the audit; not opened here. |
| `exists_regionEntropy_ring_le` | `TNLean/MPS/AreaLaw/RingEntropy.lean:213` | Translation-invariant nearest-neighbour ring of even length with unique gapped ground state: every arc has entropy at most a constant depending on `d`, `J`, `δ`. | Proved. Relevant to periodic rings as in CertifiedGaps. |

### 3.2 MPS approximation of ground states and truncation

| Lean name | File:line | Statement | Status |
|---|---|---|---|
| `norm_sub_sequentialTruncation_sq_le` | `TNLean/MPS/Tensor/VaryingBond/SequentialTruncation.lean:202` | For any family of orthogonal projections `P k` on the left blocks, `‖ψ − Φ‖² ≤ Σ_k ‖(1 − P_k) ψ‖²`, where `Φ` is the sequential truncation. Stronger than the Verstraete–Cirac bound by the factor 2. | Proved. |
| `norm_sequentialTruncation_leadingEigenprojection_sub_sq_le` | same file, `:381` | With `P k` the projection on the `D` leading eigenvectors of the reduced state at cut `k`: `‖Φ − ψ‖² ≤ Σ_{k=1}^{L−1} (1 − KyFan_D(ρ_k))`, the sum of discarded weights. `isOpenMPS_sequentialTruncation_leadingEigenprojection` (`:350`) shows that `Φ` is an open MPS of bond `D`. | Proved. **This is the Verstraete–Cirac truncation bound.** |
| `exists_isOpenMPS_norm_sub_le` | `TNLean/MPS/AreaLaw/Approximation/MPSApproximation.lean:437` | "Theorem B": the unique gapped ground vector of a chain of `L` sites is within `1/L` of a normalized open MPS of bond `chainBondDimension q R J Δ L ≤ C L^c` (`chainBondDimension_le_mul_rpow`, `:457`). | Proved. |
| `stripMPSApproximation` | `TNLean/MPS/AreaLaw/Approximation/StripApproximation.lean:329` | The same for strips of fixed width read along a snake path. | Proved; statement not read. |
| `exists_gibbsState_mpo` | `TNLean/MPS/AreaLaw/Approximation/GibbsStateMPO.lean:130` | MPO approximation of a 1D Gibbs state from the cluster expansion. | Proved; statement not read. |
| `TNLean/MPS/AreaLaw/EntropyScaling/` | 12 files | Schuch–Wolf–Verstraete–Cirac 2008: which Rényi entropy bounds do and do not imply MPS approximability. | Proved, with corrections (`docs/paper-gaps/swvc08_*.tex`). |

### 3.3 Rigorous ground-state algorithms (the existing "rigorous RG")

| Lean name | File:line | Statement | Status |
|---|---|---|---|
| `TNLean.MPS.AreaLaw.exists_theorem_one_of_valid` | `TNLean/MPS/AreaLaw/GroundStateAlgorithm/QueryProgram/TheoremOne.lean:142` | LVV 2013, Theorem 1. Fix `q ≥ 2`, `Δ > 0`. There are `P ≥ 1`, `d` such that for every valid oracle, every `L ≥ 1`, `0 < η` with `Δη ≤ 1`, and nearest-neighbour `Φ` with `0 ≤ Φⱼ ≤ 1`: the explicit program `groundStateProgram` outputs a unit open MPS `ψ` with `|⟨Γ, ψ⟩| ≥ 1 − η` for the unique gapped ground vector `Γ`, with bond bounded by `lvvSuccessiveCardBound · lvvSuccessiveBondBound`, at declared cost `≤ P (17L/(Δη) + 5L)^d`. | Proved in the declared-cost model. The `RationalTensor/` and `BoundarySDP/` subdirectories carry rational arithmetic with height bounds and approximate SDP certificates. |
| `TNLean.MPS.AreaLaw.ALVV.exists_dgAlgorithmProgram_success_poly_cost` | `…/LowEnergyAlgorithm/QueryProgram/DGTreeCost.lean:147` | ALVV 2016, Theorem 6.1. For `q ≥ 2`, `γ > 0`, `m ≥ 1`, chains of `L ≥ 2` sites with `0 ≤ Φⱼ ≤ 1` whose spectrum has a gap `γ` above the ground space `G` of dimension `k ≤ r ≤ C_r (L+1)^{p_r}`, accuracy `1/δ ≤ C_δ (L+1)^{p_δ}`: the named merge-tree program `dgAlgorithm`, for every valid oracle, has declared cost `≤ C_cost (L+2)^{P_cost}` and, on a Borel event of Haar samples of probability `> 1 − 1/L^m`, returns `k` orthonormal open MPS of polynomial bond whose span is mutually `δ/2`-close to `G`, each with energy `≤ E₀ + δ`. | Proved in the declared-cost model. |
| `…ALVV.exists_ffAlgorithmProgram_success_poly_cost` | `…/QueryProgram/FFTreeCost.lean:117` | ALVV Theorem 6.2 (frustration-free, unique ground state), overlap `≥ 1 − δ` for `1/δ` polynomial in `n`. | Proved, narrower than printed (audit). Not opened. |
| `…ALVV.exists_ldAlgorithmProgram_success_quasipoly_cost` | `…/QueryProgram/LDTreeCost.lean:295` | ALVV Theorem 6.3 (low density), quasi-polynomial declared cost. | Proved for a corrected target space (`docs/paper-gaps/alvv16_low_energy_family_scope.tex`). Not opened. |
| `…ALVV.exists_efficient_gapped_agsp`, `exists_hard_truncation_good_projector`, `exists_frustrationFree_improving_family`, `physicalFrustrationFreeTruncation_gap` | `…/ImprovingFamily/RegionalImprovingMPOFamily.lean:537`, `…/Truncation/GoodProjectorHardTruncation.lean:443`, `…/FrustrationFree/FrustrationFreeImprovingFamily.lean:676`, `…/FrustrationFree/FrustrationFreeChain.lean:393` | The AGSPs themselves: Chebyshev polynomial of a hard- or soft-truncated Hamiltonian with operator Schmidt rank `D` and contraction `Δ`, as MPOs of bounded bond; the frustration-free truncation keeps a gap `γ/(3(γ+4))`. | Proved (audit table "Chebyshev operator and hard truncation", "Efficient operators"). |
| Viable sets: `Submodule.IsViable`, `Submodule.IsCloseTo`, `…IsViable.tensorProd_of_factor_splits`, `Submodule.exists_isViable_randomSubspace`, `Submodule.IsViable.spectralProjector`, `Entropy.trimSubspace`, `Entropy.schmidtRank_cutVector_trimmed_le` | QICLean, plus `TNLean/MPS/AreaLaw/ViableSet/Basic.lean:247` (`IsViable` for one vector at a cut), `:394` (`IsViableMPS`) | The four operations of ALVV: tensoring, random sampling, error reduction by an AGSP, trimming; each with its viability and dimension bookkeeping. | Proved per the audit. QICLean declarations not inspected. |
| Detectability lemma and converse: `ContinuousLinearMap.norm_sq_complementProd_le`, `TNLean.MPS.AreaLaw.one_sub_three_mul_le_norm_sq_physicalDetectability` | QICLean `Analysis/Projection/DetectabilityLemma`; TNLean | Products of local ground projectors over any ordering. | Proved per the audit. |
| `TNLean/MPS/AreaLaw/LocalSolution/` | 18 files | Hastings, *Solving gapped Hamiltonians locally* (cond-mat/0508554): hierarchy of projections, periodic coarsening, final states. | Constructed, but **conditional** on the local residual bound (see Section 2, item 1). |

### 3.4 Two dimensions

| Lean name | File:line | Statement | Status |
|---|---|---|---|
| `TNLean.PEPS.AreaLaw.uniformAreaLaw : UniformAreaLaw` | `TNLean/PEPS/AreaLaw/AreaLawTheorem.lean:60`; the proposition is at `TNLean/PEPS/AreaLaw/RegionalStates/Regions/TheoremStatements.lean:78` | For `q ≥ 1`, range `R`, `J > 0`, `Δ > 0` there is `C ≥ 0` (closed form `uniformAreaLawConstantClosed q R J Δ`) such that for **every finite `Λ ⊂ ℤ × ℤ`** (holes and disconnected sets allowed), every Hermitian range-`R` interaction with terms of norm `≤ J`, every unique ground vector with global gap `Δ`, and every region `A`: `S(A) ≤ C · |∂_Λ A|` (edges of the induced graph crossing the cut). No frustration-freeness, no local gap, no translation invariance. | Proved in TNLean, "independently formalized from the manuscript". Source: OpenAI, *A two-dimensional area law from a global spectral gap*, Theorem 1.1, `openai/math@adc7f124`. The Mathlib-only restatement `verification/area-law-2d/Challenge.lean` has **no** Comparator-checked solution ("No Comparator acceptance is claimed", its README). |
| `uniformAreaLaw_vertex_boundary_bounds`, `rectangularEntropyAreaLaw`, `squareEntropyAreaLaw` | `AreaLawTheorem.lean:66-90` | Corollary 1.2 and the square-grid specialization. | Proved. |
| `TNLean.PEPS.AreaLaw.FrustrationFree.frustrationFreeAreaLaw` | `TNLean/PEPS/AreaLaw/FrustrationFreeAreaLaw.lean` | The frustration-free case by a shorter route (sweep of the range projections of the terms instead of time filtering), following the reading note `docs/audits/2026-11-18_finite_range_frustration_free_area_law.tex`. Still a global gap and a unique ground state; this is not the Anshu–Arad–Gosset theorem and makes no local-gap assumption. | Proved. |
| `TNLean.PEPS.Approximation.polynomialPEPSApproximation` | `TNLean/PEPS/Approximation/PolynomialPEPSTheorem.lean:107`; proposition at `TNLean/PEPS/Tensor/SquareLattice/Basic.lean:89` | For `q ≥ 2`, `J, Δ > 0` there are `C, c > 0` such that the unique gapped ground vector of any nearest-neighbour Hamiltonian on the `L × L` grid, `L ≥ 2`, has a PEPS approximation with bond `C L^c` within `1/L` (normalized vectors, up to a phase; `HasPEPSApproximation`). | Proved, from the second OpenAI manuscript. Existence only; nothing about contracting the PEPS. |
| PEPS fundamental theorems | `TNLean/PEPS/FundamentalTheorem/`, checked by `verification/TNLeanComparator/PEPSFundamentalTheorem/` | Two injective (or normal) PEPS on a connected graph (cycles, tori) with the same state differ by a gauge on the bonds; after Molnár et al., arXiv:1804.04964. | Proved; individual statements not read. |
| PEPS parent Hamiltonians, `G`-injectivity, toric code, quantum doubles | `TNLean/PEPS/ParentHamiltonian/`, `Injectivity/`, `Examples/` | After Schuch–Cirac–Pérez-García, arXiv:1001.3807. | Proved per README; not opened. |

### 3.5 MPS structure theory

| Lean name | File:line | Statement | Status |
|---|---|---|---|
| `MPSTensor.fundamentalTheorem_singleBlock` | `TNLean/MPS/Tensor/Gauge/FiniteLength.lean:80` (`_finiteLength` at `:144`) | `A` injective and `SameMPV A B` imply `GaugeEquiv A B` (`B i = X A i X⁻¹`). | Proved; Comparator challenge in `verification/TNLeanComparator/MPSFundamentalTheorem/`. |
| `fundamentalTheorem_equal_afterBlocking`, `…_proportional_afterBlocking`, `fundamentalTheorem_equal_of_isBNTSectorPresentation` | `TNLean/MPS/FundamentalTheorem/Sectors/AfterBlocking.lean:208` | Multi-block fundamental theorem for arbitrary tensors after blocking, via bases of normal tensors. | Proved. |
| `MPSTensor.cumulativeSpan_eq_top_of_isNormal_sharp` | `TNLean/MPS/Tensor/Words/WordSpan.lean:115` | Quantum Wielandt: a normal tensor spans the matrix algebra at length `D² − dim(span A) + 1`. | Proved (channel-generic part in QICLean). |
| Canonical forms | `TNLean/MPS/CanonicalForm/` | Left-canonical forms, BNT presentations, periodic sectors, open-boundary canonical form with positive Schmidt weights (`OpenBoundary/OBCCanonicalEndpoints.lean:214` uses `singularValues`). | Proved. |
| Parent Hamiltonians and gaps | `TNLean/MPS/ParentHamiltonian/` | Intersection property, unique ground states for injective/normal tensors, martingale gap bound (`Gap/Filtration/`), long-range and periodic gaps, uncle Hamiltonians. Knabe-type criteria are imported from QICLean (`Spectral/Gap/FiniteRangeKnabe`). | Proved. |
| Transfer maps | `TNLean/MPS/Transfer/`, QICLean `Channel/`, `Kraus/`, `Algebra/PerronFrobenius/` | Quantum Perron–Frobenius, primitivity, peripheral spectrum, exponential decay of correlations. | Proved. |
| `rg_flow_converges_of_isInjective` | `TNLean/MPS/RFP/FlowLimit.lean:107` | For an injective left-canonical tensor the dyadic powers of the transfer map converge to an idempotent (the exact blocking RG flow converges). `cubePhaseTensor_not_tendsto_dyadic_transferMap` shows it fails for the full multi-block assembly. | Proved. |
| RFP main theorem | `TNLean/MPS/RFP/MainTheorem.lean` | Equivalence of: `⨁ B_j` is a renormalization fixed point; zero correlation length; commuting nearest-neighbour parent Hamiltonian with the expected ground space. Corrected from arXiv:1606.00608 Theorem 3.10. | Proved. |
| MERA entropy | `TNLean/MPS/Preparation/Tree/RingMERA.lean:55` (`inductive MERA`), `:380` (`vonNeumannEntropy_interval_le`) | A ring MERA of isometry layers; entropy of an interval bounded through its cut rank. | Proved. The only MERA content. |
| Lieb–Robinson | `TNLean/MPS/AreaLaw/ProjectorFactorization/LiebRobinson.lean:153` (`ManyBody.ChainInteraction.norm_heisenberg_commutator_le_hastings_rescaled`), QICLean `ManyBody/Dynamics/` | Commutator bound for Heisenberg evolution on chains and graphs. | Proved; the general bound is in QICLean. |
| TDVP | `TNLean/MPS/Tensor/VariationalEvolution.lean`, `TangentSpace.lean` | Tangent space of uniform MPS; the projected Schrödinger equation conserves energy and norm. | Proved; no error bound against the true evolution. |

## 4. Infrastructure for the new direction

"Exists" means present in TNLean or imported from QICLean by name. "Missing" means no hit for the
obvious keywords in `TNLean/` and no QICLean import whose name suggests it.

### 4.1 Representation of tensors and networks

- **MPS.** `abbrev MPTensor (α β) := α → Matrix β β ℂ`, with `MPSTensor d D` and
  `MPOTensor d D` as special cases (`docs/tensor_type_unification.md`). Scalars are `ℂ`, index
  types are finite types, operators are `Matrix`. Blocking `L` sites uses the physical index
  `Fin L → α`, never `Fin (d^L)`.
- **Open chains with site-dependent bond dimension.** `OBCChainTensor`, `VaryingBondChain`,
  `Kraus.Chain.eval`; the predicate `IsOpenMPS L q D ψ`
  (`TNLean/MPS/Tensor/VaryingBond/OpenMPS.lean:87`) says that `ψ : (Fin L → Fin q) → ℂ` is a
  scalar times an open MPS with internal bonds `≤ D`. This is the natural type for a DMRG output.
- **Many-body vectors.** `EuclideanSpace ℂ (Fin L → Fin q)` (chains) or
  `EuclideanSpace ℂ (↥Λ → Fin q)` (planar domains). Hamiltonians are QICLean interactions
  (`ManyBody.ChainInteraction L q R`, `BondInteraction L q`, `PlaneInteraction Λ q R`) with
  `.hamiltonian : Matrix …`.
- **PEPS.** `structure TNLean.PEPS.Tensor (G : SimpleGraph V) (d : ℕ)` with
  `bondDim : Edge G → ℕ` and `component : (v : V) → (incident-edge labels) → Fin d → ℂ`;
  contraction is the explicit sum `stateCoeff A σ = ∑ η, ∏ v, A.component v … (σ v)`
  (`TNLean/PEPS/Tensor/Network/Defs.lean:42-60`).
- **General networks.** `TNLean/Network/DependentBond/DependentBondNetwork.lean`: directed
  multigraphs with a virtual alphabet per edge, contraction by summing endpoint configurations.
- **Not used:** `PiTensorProduct` appears only as an import in 17 files of the symmetry and
  canonical-form layers; there is no abstract tensor type with named legs, no string-diagram or
  monoidal-category calculus, and no notion of contracting a sub-network into a single tensor
  with a tracked error.

### 4.2 Checklist

| Topic | Status | Where / remark |
|---|---|---|
| Singular values | Exists in Mathlib (`Mathlib.Analysis.InnerProductSpace.SingularValues`), used in three TNLean files | `TNLean/MPS/AreaLaw/MixedProjector/WeightedSpectrum.lean:72-121`, `TNLean/MPS/ParentHamiltonian/ProjectorDefect/FNWLowerBoundary.lean:246` |
| Eckart–Young (best rank-`D` approximation is the SVD truncation, in operator or Frobenius norm) | **Missing by name.** The half that DMRG needs is there in another form: discarded weight `1 − KyFan_D(ρ)` of the leading eigenprojection (`SequentialTruncation.lean:381`, QICLean `Spectral/Eigenvalue/KyFanNorm`). Optimality of that truncation was not found. |
| Schmidt decomposition, Schmidt rank | Exists | QICLean `Channel/Schmidt/{Decomposition,Rank,Trimming,TrimmingEnergy,MaximalOverlap}`; `cutMatrix`, `cutVector`, `schmidtRank` used in 42 TNLean files |
| Operator Schmidt rank (bond dimension of an operator across a cut) | Exists | QICLean `Algebra/OperatorSchmidt/`; `operatorSchmidtRank_*` throughout `MPS/AreaLaw/` |
| MPS truncation error (Verstraete–Cirac) | **Exists** | `norm_sub_sequentialTruncation_sq_le`, `norm_sequentialTruncation_leadingEigenprojection_sub_sq_le` (Section 3.2) |
| Energy change under trimming | Exists by name | QICLean `Channel/Schmidt/TrimmingEnergy`; not inspected |
| HOSVD / Tucker | Missing | no hits |
| Hilbert–Schmidt / Frobenius norm, trace norm, operator norm | Exist | `Matrix.Norms.L2Operator` is the default operator norm; 105 files mention Frobenius or Hilbert–Schmidt, 72 the trace norm; QICLean `Analysis/Norm/`, `Analysis/TraceNorm/` (including `RectangularTraceNormTruncation`) |
| Injective / projective cross norms on tensor products | Missing | no hits |
| Banach fixed point, `ContractingWith`, Lipschitz maps on spaces of tensors | **Missing.** One unrelated `LipschitzWith` hit. Convergence results are spectral (power decay of a transfer map, `QICLean.Spectral.Radius.PowerDecay`), not contraction-mapping arguments on a nonlinear map of tensors. |
| 2D classical partition function as a tensor network | Minimal | `TNLean/PEPS/Examples/Classical.lean`: Gibbs weights of a nearest-neighbour classical model on a torus as a PEPS, `stateCoeff_classicalPEPS` gives `e^{−βH(σ)/2}`. `partitionFunction` otherwise occurs only in a 1D binary-cycle example (`TNLean/MPS/Examples/BinaryCycle/BinarySupport.lean:98,176`, `Z = tr Wᴺ`). No row-to-row transfer matrix of a 2D model, no free energy, no thermodynamic limit. |
| Ising model | Only as algebra | `TNLean/MPS/Examples/Ising/` is the Ising *fusion category* (F-symbols, fusion rules) for MPO symmetries; `TNLean/Algebra/IsingCrossingCoefficients.lean`. `TNLean/PEPS/AreaLaw/Ferromagnet/IsingComparison.lean` takes the Ising two-point decay as an external input. No Onsager solution, no critical temperature, no transfer-matrix spectrum of the 2D model. |
| Kramers–Wannier | Only as an MPO | `TNLean/MPS/Examples/KramersWannier/` (12 files): the duality as a non-invertible MPO symmetry, its action, bimodule and circuit. Not the statistical-mechanics duality `β ↔ β*` of partition functions. |
| Transfer-matrix spectral theory, Perron–Frobenius | Exists for CP maps and nonnegative matrices | QICLean `Channel/Irreducible`, `Channel/Peripheral`, `Kraus/PrimitiveFixedPoint`, `Algebra/PerronFrobenius/{RankOne,Substochastic,Idempotent,MatrixStabilization}`; TNLean `MPS/Transfer/` |
| Variational principle, Ritz values | Exists | QICLean `Spectral/Eigenvalue/{HermitianExtremalEigenvalues,GroundEnergyBounds,RitzCompression,CompressionEnergyBounds}`, `Spectral/LowEnergy/RitzGroundSpaceCloseness`; `minEigenvalue` in 53 TNLean files. Upper bounds on `E₀` from a trial vector are routine with this. |
| Lower bounds on `E₀` from a residual (Temple, Weinstein, Kato) | **Missing by name.** No hit for Temple or Weinstein; every "Kato" hit is the author K. Kato. Possibly related: QICLean `Spectral/Perturbation/{GroundEnergyResidual,ResidualComparison,GapPerturbation}` and `Analysis/Order/LowEnergyPerturbation` (imported by 2–4 TNLean files each; contents not inspected). |
| Eigenvector perturbation (Davis–Kahan, sin Θ) | **Missing by name.** The role is played by subspace closeness: `Submodule.IsCloseTo δ S T`, `RitzGroundSpaceCloseness`, and the hard-truncation comparison `ManyBody.Interaction.exists_region_hard_truncation_spectral_comparison` (two-sided closeness of low-energy spaces of `H` and a truncated `H̃`). `TNLean/Algebra/TruncationSpectralComparison.lean:45,196` compares dimensions of spectral subspaces under truncation. |
| Weyl inequalities | Exists | QICLean `Analysis/Order/WeylMonotonicity`; used in `LowEnergyAlgorithm/Truncation/` |
| Courant–Fischer min-max | Missing by name | no hits |
| Matrix exponential, Trotter product formula, Duhamel | Exponential exists; product formula exists by name | QICLean `Analysis/Exponential/{ProductFormula,UnitaryEvolution,KroneckerExponential,TraceExponentialPerturbation,MatrixFilter}`; cluster expansion of `e^{−βH}` in `Analysis/ClusterExpansion/` and `ManyBody/Hamiltonian/ClusterExpansion/`. No TNLean file uses a Trotter error bound (the single hit says a proof avoids one, `TNLean/MPS/AreaLaw/FilteredWires/SweepSplit.lean:17`). |
| Reflection positivity | Exists in QICLean by name | `QICLean.ManyBody.ReflectionPositivity.OnSite`, imported once (`…/Truncation/SoftTruncationEnergyCounterexample.lean:10`). Relation to `RPRing` of CertifiedGaps unknown. |
| AGSP, Chebyshev AGSP | **Exists, extensively** | Section 3.3; `Submodule.IsSpectralProjector`, `Submodule.exists_isSpectralProjector_chebyshev`, `Polynomial.Chebyshev.half_exp_sqrt_le_eval_T` |
| Viable sets | **Exists** | `Submodule.IsViable`, `TNLean/MPS/AreaLaw/ViableSet/` (10 files) |
| LVV / ALVV algorithms | **Exists** | Section 3.3 |
| Detectability lemma | Exists | Section 3.3 |
| Lieb–Robinson | Exists | Section 3.5 |
| Isometries, isometric bond compression | Exist | QICLean `Analysis/Isometry/`; `TNLean/MPS/Tensor/IsometricBondCompression.lean`, `VaryingBond/IsometricChain.lean`, `Preparation/Tree/IsometryTree.lean` |
| "Renormalization" | Exact fixed points only | `MPS/RFP/`, `MPS/Transfer/RenormalizationFixedPoint/`, `PEPS/Tensor/SquareLattice/SquareLatticeBoundaryRFP*.lean`: blocking fixed points with zero correlation length. No approximate RG map with an error bound, no flow in a neighbourhood of a fixed point, no linearization or stable-manifold statement. |
| Coarse-graining | Combinatorial | `MPS/AreaLaw/LocalSolution/{PeriodicCoarsening,RoundedPeriodicCoarsening}.lean` (Hastings 2005), ALVV merge tree, dyadic hierarchy of the PEPS approximation. All act on states or subspaces of a quantum chain, none on a 2D tensor network of Boltzmann weights. |
| DMRG, TEBD, TRG, HOTRG, TNR, CTMRG | Missing | no hits (the many `corner` hits are matrix corners in the canonical-form proofs) |
| Exact rational arithmetic for tensors | Exists for LVV | `TNLean/MPS/AreaLaw/GroundStateAlgorithm/RationalTensor/` (34 files): rational codes, height and bit-size bounds, rational Gram and local-energy contractions; `BoundarySDP/` and QICLean `Channel/BoundarySDP/RationalCertificateTests`. This is the closest thing to "numerical data as a theorem", but it is used inside an existence proof, not to check an external numerical output. |
| Interval arithmetic, kernel-checked numerics | Not found | no `native_decide`; `decide` occurs only for small finite facts |

### 4.3 What this means for the two projects

**Rigorous DMRG.** Most of the *a priori* side exists: ground states of gapped chains are MPS of
polynomial bond (three independent proofs), there are explicit algorithms with proved success
probability, and the truncation error of an MPS is controlled by discarded weights. What a
certificate for a *given* DMRG output would need and is absent:

1. a lower bound on `E₀` from the energy variance of the MPS and a gap assumption or bound
   (Temple/Kato), or from a dual object;
2. a bound on `‖ψ − Ω‖` from the residual and the gap (the content of Davis–Kahan in rank one) —
   the ingredients (`IsGapped`, Ritz closeness, `IsCloseTo`) are present, the statement is not;
3. evaluation of `⟨ψ|H|ψ⟩` and `⟨ψ|H²|ψ⟩` for a concrete MPS with rational entries inside the
   kernel — `RationalTensor/` has the contraction formulas and height bounds, not an evaluator
   meant for data;
4. a certified gap for a concrete Hamiltonian. TNLean proves gaps for parent Hamiltonians and
   solvable examples; `docs/open_problems.md:159` records the spin-1 Heisenberg gap of
   arXiv:2611.11049 as "not in the library".

**Rigorous tensor RG.** Essentially a green field. Reusable pieces: the PEPS `Tensor` structure
and its contraction, `DependentBondNetwork`, the classical-model PEPS, operator Schmidt rank,
trace and Hilbert–Schmidt norms, isometries and polar decomposition
(QICLean `Analysis/FunctionalCalculus/MatrixPolar`), Perron–Frobenius for nonnegative matrices.
Absent: a tensor with four legs as a first-class object with a norm, a coarse-graining map
`T ↦ T'` on such tensors, a per-step error bound for replacing a pair of tensors by a truncated
one, propagation of local truncation errors to the partition function (which needs positivity or
a norm that is multiplicative under contraction), any Banach-space fixed-point machinery, and
all of the 2D Ising model.

## 5. Toolchain

| Item | Value | Source |
|---|---|---|
| Lean | `leanprover/lean4:v4.38.0-rc1` | `lean-toolchain` |
| Mathlib | tag `v4.38.0-rc1`, commit `59eeb892afd065d2c2235b764388c2ea2f47e00b` | `lakefile.toml`, `lake-manifest.json` |
| QICLean | `LionSR/QICLean` at `1260cbc36562bf020e3b7d315ac9a597fdf39ef1` | `lakefile.toml` |
| CSLib | `leanprover/cslib` at `700f9ee9…`; only `Cslib/Algorithms/Lean/Query/` is imported (the `FreeM` query monad of the algorithm theorems) | `lakefile.toml` |
| checkdecls | `PatrickMassot/checkdecls` at `3d425859…` | `lake-manifest.json` |
| Inherited | plausible, LeanSearchClient, importGraph and the rest of Mathlib's dependencies | `lake-manifest.json` |
| Lean options | `relaxedAutoImplicit = false`, `maxSynthPendingDepth = 3`, Mathlib standard linters | `lakefile.toml` |

- **Mathlib cache.** Feasible and mandatory: "Never build Mathlib from source"
  (`docs/lake_build_cache.md:3`); `scripts/lake_build_locked.sh` fetches the prebuilt artifacts
  and refuses to build without them. The README gives `lake exe cache get && lake build`.
- **No cache for TNLean or QICLean themselves** was found, apart from the CI cache of the nightly
  build (`docs/ci-automation.md:41-42`). Both must be compiled locally.
- **Build cost.** Not documented as a total. The only figures: a changed module must compile in
  under 50 seconds, and the pull-request build step stops after 25 minutes
  (`docs/ci-automation.md:27-28`). With 3,831 modules under a 50-second cap, a full build is many
  CPU-hours in the worst case; the real figure is unknown.
- **This machine.** `~/.elan/toolchains` holds only `v4.36.0-rc1` (the CertifiedGaps toolchain).
  `/home/user/tnlean/.lake` does not exist. Building TNLean here needs the `v4.38.0-rc1`
  toolchain, the Mathlib cache for `59eeb892`, network access to GitHub for QICLean and CSLib,
  and a full compile of QICLean and TNLean.
- **Compatibility with CertifiedGaps.** CertifiedGaps pins Lean `v4.36.0-rc1` and Mathlib
  `807d3836…` (`/home/user/CertifiedGaps/lean-toolchain`, `/home/user/CertifiedGaps/lakefile.toml`).
  Depending on TNLean from CertifiedGaps therefore requires moving CertifiedGaps two toolchain
  steps forward, or a separate package for the new work.
- **Standalone challenges** use older pins: `verification/area-law` was validated with
  `v4.37.0-rc2`, `verification/area-law-2d` uses `v4.35.0-rc3` (their READMEs).

## 6. Existing plans for rigorous RG / DMRG

No document plans tensor RG, DMRG certification or numerical certificates as a TNLean project.
What touches the topic:

- `docs/campaign/README.md:40-51` lists the eight campaigns. Four are the 1D
  area-law/algorithm line: `hastings-area-law` (#9829), `aklv-area-law` (#9831),
  `lvv-ground-state-algorithm` (#9832), `alvv-rg-algorithm` (#9833, "Rigorous
  renormalization-group algorithm and area laws for low-energy states"). The
  `intro.html` of the ALVV and LVV campaigns still says that parts are "in review" and that
  running times are not formalized; the December 25 audit and the sources show the three ALVV
  algorithm theorems and LVV Theorem 1 as proved in the declared-cost model. The campaign texts
  appear to be older than the code.
- `docs/audits/2026-12-25_alvv_assertions.md`: assertion-by-assertion comparison of
  arXiv:1602.08828 with the library. Its nine "missing" items are mostly running times derived
  from matrix-multiplication counts and the gap-free outer loop ("iterate over values and keep
  the lowest states", line 1618 of the source).
- `docs/open_problems.md:194-215`, "Problems suited to a finite certificate": item 3 (AKLT gaps on
  hexagonal and decorated lattices from a positive-semidefinite certificate for `H² ≥ γH` composed
  with a proved finite-size criterion), item 6 (the finite inputs of the spin-1 Heisenberg gap
  bounds: "enclosures of thermal traces of small rings and variational energy bounds … the
  deduction from these inputs is formalized and the inputs are certified separately"), item 7
  (the dual SDP certificate for Néel order). These are the only places where kernel-checked
  numerical data is discussed, and they are listed as open.
- `docs/open_problems.md:159`: the uniform gap of the spin-1 Heisenberg chain, citing
  arXiv:2611.11049, "Not in the library".
- `docs/new-results/`: 30 notes on original results (MPO symmetries, PEPS boundaries, word-record
  and ferromagnetic area laws, `rapid-peps-gibbs-preparation.md`,
  `frustration-free-matrix-multiplication-cost.md`). None was opened; none has a title about RG
  or DMRG.
- `Notes/main.tex`: 135 lines titled "Notes on Lean formalization of QMB", almost entirely
  preamble.
- `Papers/`: sources of 16 papers on MPS/PEPS structure theory. None on TRG, DMRG or the area-law
  algorithms (those sources are cited as `References/…` or `gapped-2d-notes/…`, which are not in
  the checkout).

## 7. Not verified

1. **No compilation.** Nothing was built or elaborated. That the library compiles at this commit
   and that the headline theorems depend only on `propext`, `Quot.sound`, `Classical.choice` rests
   on the repository's CI description and the Comparator record for the 1D area law only.
2. **QICLean is not on this machine.** Its `sorry`/`axiom` status, and the statements of
   `IsGapped`, `groundSpace`, `regionEntropy`, `Submodule.IsViable`, `IsCloseTo`, the
   detectability lemma, Lieb–Robinson, the Ritz and perturbation modules, the product formula and
   the reflection-positivity module, were not read. A large part of the analytic content of the
   area-law proofs lives there.
3. **Counts are text searches.** A `sorry` produced by a macro or an axiom introduced under
   another keyword would not be seen; none is suggested by the conventions (`CLAUDE.md`, "Proof
   integrity blockers").
4. **Statements not read in full** are marked in the tables: the ALVV frustration-free and
   low-density algorithm theorems, the ALVV area-law theorems, the AKLV frustration-free
   theorems, strip and Gibbs approximations, PEPS fundamental theorems and parent Hamiltonians.
   Their status is taken from `docs/audits/2026-12-25_alvv_assertions.md`, module docstrings and
   the README.
5. **Fidelity to sources** (that a Lean statement says what the paper says) was not checked
   beyond reading the Lean statement and its docstring. The repository records its own review
   status as "unchecked" by a second person.
6. **"Missing" is a keyword verdict.** A result may exist under a name that none of the searches
   matched, particularly in QICLean.
7. **The 2D area law** has no Comparator-accepted solution against its Mathlib-only statement;
   the claim is the TNLean theorem `uniformAreaLaw` itself, stated with QICLean definitions.
