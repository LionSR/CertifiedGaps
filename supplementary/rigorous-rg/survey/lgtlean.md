# Survey of LGTLean (`/home/user/lgtlean`)

Read-only survey made on 2026-12-27 of the checkout at commit `af232b7` (a single squashed commit,
dated 2026-12-27, "docs: sync Waves 86-93 results across README/conjectures/plan and fix GFM tables
(Wave 94)"). Nothing was built: there is no `.lake/` directory in the checkout, and `lake build`
was not run. All statements below are read from Lean signatures, module docstrings, `README.md`,
`docs/` and `comparator/`. Paths are relative to `/home/user/lgtlean`. Section 6 lists what could
not be verified.

Purpose: an inventory of what is proved, for a project on numerical renormalization methods that
prove theorems (targets: a mass gap from strong to weak coupling along the tensor-RG roadmap of
Meurice, arXiv:2612.06189; rigorous tensor RG for the 2D Ising model; rigorous DMRG certificates).

## 0. Summary of the findings

- 3552 Lean files, 1,202,060 lines under `LGTLean/`, 46,897 `theorem`/`lemma` declarations, all
  imported by the root `LGTLean.lean` (3552 imports, none missing).
- `sorry`, `axiom`, `native_decide`, `admit`: **zero** occurrences under `LGTLean/`. The 23 `sorry`
  in the repository are all in `comparator/*/Challenge.lean`, where they are intended (statement
  files; the matching `Solution.lean` proves them from the library). CI greps for these words
  (`.github/workflows/ci.yml:26-28`).
- The library is far beyond "Hamiltonian LGT on finite lattices in the flux basis". It has, with
  explicit constants and uniform in the volume: the strong-coupling mass gap and linear confinement
  for the untruncated Kogut–Susskind Hamiltonian of `SU(N)`, `U(N)`, `SO(N)`, `Sp(N)` and compact
  groups with a link gap, in every dimension `d ≥ 2`, on finite tori, open lattices and on `ℤ^d`;
  an area law for Wilson loops; Peter–Weyl for every compact group; a transfer matrix of the
  Wilson action with its Hamiltonian limit; a volume-uniform gap at **every** coupling for the
  heat-bath (not Kogut–Susskind) Hamiltonian of 2D finite-group gauge theory; the full phase
  diagram of 2D `ℤ₂` gauge theory up to its critical point.
- **Nothing connects strong to weak coupling for a nonabelian group in `d ≥ 2` space dimensions**,
  and nothing concerns the continuum limit; `docs/mass_gap.md:255-260` and `CLAUDE.md` say so
  explicitly. There is no tensor renormalization group (TRG/HOTRG), no Migdal–Kadanoff map as an
  RG step, no purity-doubling criterion (planned as Stage 14 only), and no mention of Meurice or
  arXiv:2612.06189 anywhere in the repository.
- The reusable machinery for rigorous RG is real: a polymer/hard-core-gas calculus
  (Kotecký–Preiss-type criteria proved without series), a cluster equation solved by a fixed-point
  theorem (Brouwer, not a contraction), truncation of infinite-dimensional link spaces with error
  bounds, truncated cluster expansions that are tensor networks with bond-dimension bounds, and
  reflection positivity with chessboard estimates.

## 1. Directory map

Line counts are `wc -l` over `*.lean`.

| Area | Lean lines | Files | Content |
|---|---:|---:|---|
| `LGTLean/Examples/` | 292,528 | 799 | Despite the name, most headline theorems live here: `Z2Square/` (25.6k; 2D `ℤ₂` gauge theory, Wegner duality, phase diagram, topological order), `OneLink/` (25.6k; one-link and one-plaquette integrals, Gross–Witten–Wadia, Weingarten, Toeplitz/Painlevé, character expansion of the Itzykson–Zuber correlator), `PEPS/` (24.2k), compact QED, glueballs, deconfinement, area laws, thermal networks. |
| `LGTLean/Net/` | 266,370 | 802 | Gauge-theory-free analysis meant to move to QICLean: nets of local algebras, Schrieffer–Wolff (`SchriefferWolff/` 21k, `LocalSchriefferWolff/` 14.6k), product formulas/Trotter (`ProductFormula/` 24k), leakage, cluster expansions of Gibbs states, polymer sums, heat baths and conditional projections, reflection positivity/chessboard/Peierls, cutoff spectra, kernels, `TensorNetwork/` (741 lines). |
| `LGTLean/Models/` | 241,837 | 723 | One directory per model. `YangMills/` (82.7k, 244 files: untruncated compact-group Kogut–Susskind theory, strong coupling, infinite volume, Wilson-loop area law, Coulomb bounds, glueballs, fermions), `FluxMatter/` (19.5k), `SU2Lattice/` (17.3k), `Orbifold/` (12.9k), `Schwinger/` (9.6k), `PureGauge/` (8.9k, finite groups), `TransferMatrix/` (5.6k), quantum link, dimer, `ℤ₂` chains, etc. |
| `LGTLean/Reduction/` | 201,796 | 563 | Elimination of gauge or matter fields, dualities, truncations; `ProductVacuum/` (24.8k: the perturbed-product-vacuum gap theorem, polymer expansion, entropy bounds), `Digital/` (15.7k), `FermionElimination/` (15k), `UniformTrotter/`, `Thermal/`. |
| `LGTLean/Realization/` | 76,708 | 241 | Concrete link and matter algebras: finite groups, flux basis, `SU(2)` representation basis, Peter–Weyl and Fourier transform of compact groups, Casimir/heat kernels, link gaps of classical groups, fermionic Gaussian states (12.5k). |
| `LGTLean/States/` | 60,259 | 186 | Gauge-invariant MPS and PEPS (`PEPS/` 31.8k), gauging map, MPO gauging, ground-state MPS/PEPS. The only layer importing TNLean. |
| `LGTLean/Gauge/` | 34,752 | 146 | Lattices (12.7k), links, gauge group action, Wilson lines, Kogut–Susskind interaction, heat-bath gap on rectangles and the torus, rectangle integration. |
| `LGTLean/Rep/` | 5,879 | 26 | Representations of the observable algebra, physical subspace, sectors. |
| `LGTLean/DualWeights/` | 4,035 | 11 | Dual (strong-coupling) weights of Yang–Mills with `SU(N)` Haar integrals; negative-weight statements. |
| `LGTLean/Euclidean/` | 3,504 | 10 | **Not** the Wilson-action Euclidean theory: Skopenkov's linearization identity for `SU(2)`/`S²`/`S⁷` on triangulated discs (arXiv:2012.02591) and winding sums of 0+1-dimensional QCD (arXiv:1307.1416). Stated to be "outside the scope of `docs/plan.md`; no other module imports them" (`LGTLean/Euclidean/TriangulatedDisc.lean`, module docstring). |
| `LGTLean/StrongCoupling/` | 3,084 | 10 | Sign rules and hadron traces of strong-coupling lattice QCD (sign problem). |
| `LGTLean/TauCeti/` | 2,701 | 12 | Copied `SU(2)` Clebsch–Gordan files (subdirectories). |
| `LGTLean/SubsetMethod/` | 2,558 | 3 | Positivity of center-subset sums of Dirac determinants; `Certificates.lean` (1944 lines) checks computer-algebra expansions with `ring`. |
| `LGTLean/Torelon/` | 2,537 | 7 | Loop integrals, Bessel series, Wilson vertices. |
| `LGTLean/HeavyDense/` | 2,228 | 6 | Heavy-dense QCD: hopping expansion, pressure, large `N_c`. |
| `LGTLean/CenterSubsets/` | 1,817 | 7 | Center-subset method, a counterexample. |
| `LGTLean/SignProblem/` | 245 | 1 | Modular spectrum. |
| `comparator/` | 3,121 | 28 | Nine results in `lake comparator` format (section 3). |
| `docs/` | — | 314 | `plan.md` (4690 lines), `mass_gap.md`, `conjectures/` (115 entries), `paper-gaps/` (TeX notes on errors in sources), `new-results/`, `sources/`. |
| `Papers/` | — | 1 | `NOTICE.md` only; sources are fetched by `scripts/fetch_papers.py`. |
| `scripts/` | — | 41 | Python/C++ numerical checks of conjectures; not part of proofs. |

Layering (README.md:39-53, CLAUDE.md "Architecture"): Net → Gauge → Rep → Realization → Reduction
→ Models → States; `Examples/` and the small topical directories sit on top.

## 2. Headline theorems

"Proved" means: a Lean theorem in a file with no `sorry`/`axiom`, with all hypotheses in the
signature. I read the signature for the entries marked (sig); for the others I rely on the module
docstring and the README row. No headline theorem depends on `sorry`, `axiom` or `native_decide`,
because none exists under `LGTLean/`; I could not run `#print axioms` (no build).

### 2.1 Kogut–Susskind Hamiltonian, Gauss law, physical Hilbert space

| Statement | Lean name, location | Status |
|---|---|---|
| Gauge invariance of the Kogut–Susskind Hamiltonian for any gauge group and lattice; covariance of Wilson lines | `LGT.GaugeSystem.KogutSusskind.commute_gauge_hamiltonian`, `conj_gauge_wilsonLoop` (README.md:65-66) | proved |
| Group-element basis: gauge-invariant iff constant on gauge orbits; Wilson loop diagonal with the character of the holonomy | `LGT.GroupElement.gauge_invariant_iff`, `wilsonLoop_tensorBasis` (README.md:68, 70) | proved |
| Flux-basis links for `U(1)` (integer flux) and `ℤ_M`; truncated links are gauge links | `LGT.AbelianFlux.integerLink`, `zmodLink`, `cutoffLink` (README.md:71-72) | proved |
| Physical Hilbert space for a compact group: gauge-invariant algebraic states are dense in the gauge-invariant vectors of `L²(G^E; ℂ^m)`; the Kogut–Susskind Hamiltonian is essentially self-adjoint there, has discrete spectrum and generates a unitary flow | `LGT.YangMills.topologicalClosure_map_physical_eq_physicalStateL2`, `isSelfAdjoint_physicalOperatorL2`, `existsUnique_unitaryFlow_physicalL2`, `spectrumSet_couplingHamiltonian` (README.md:200-201) | proved; finite lattice, faithful unitary matrix representation |
| Spectra of truncated theories converge to the untruncated ones at every coupling on a finite lattice (cutoff `E² ≤ r`, `|E| ≤ M`, `j ≤ J`), eigenvalues decreasing in the cutoff | `LGT.YangMills.tendsto_gap_cutoff` (`LGTLean/Models/YangMills/CutoffSpectrum.lean:241`), `minMaxValue_cutoff_le` (README.md:203) | proved |

### 2.2 Peter–Weyl, Haar integration, characters

| Statement | Lean name, location | Status |
|---|---|---|
| Peter–Weyl for **every compact topological group** (not necessarily Lie or metrizable): a complete family of irreducible unitary representations exists and its matrix coefficients are dense in `L²(G)` | `LGT.CompactGroup.dualFamily` (`LGTLean/Realization/CompactPeterWeyl.lean:482`), `IrrepFamily.orthogonal_coeffSpanL2` (`:381`) | proved in this library |
| `√(dim j) D^j_{mn}` is a Hilbert basis of `L²(G)`; the Fourier transform is unitary and intertwines left/right translations | `LGT.CompactGroup.IrrepFamily.peterWeylBasis` (`LGTLean/Realization/CompactFourier.lean:214`), `fourier`, `linkL2_leftHom`, `linkL2_rightHom` (README.md:109) | proved |
| `SU(2)`: density by Clebsch–Gordan and Stone–Weierstrass, completeness of the spins | `LGTLean/Realization/SU2PeterWeylDense.lean` | proved |
| Heat kernel of the Casimir as a uniformly convergent sum over representations; kernels multiply | `LGT.RepFunctions.limitKernel`, `integral_limitKernel_mul_limitKernel` (`LGTLean/Realization/HeatKernel.lean`) | proved |
| Link gaps: least nonzero Casimir `C_F = (N²−1)/(2N)` for `SU(N)`, `(N−1)/4` for `SO(N)`, `(2N+1)/4` for `Sp(N)` | `LGT.RepFunctions.isLeast_casimir_eigenvalue_specialUnitary`, `hasLinkGap_specialOrthogonal`, `hasLinkGap_compactSymplectic` (README.md:202, 213) | proved |
| Haar measure: hypotheses are `IsProbabilityMeasure μ`, `μ.IsMulLeftInvariant`, `μ.IsOpenPosMeasure` on the matrix group (e.g. `ClassicalStrongCoupling.lean:228-231`). Explicit `SU(N)` integrals: `LGTLean/DualWeights/SpecialUnitaryHaar.lean`, `LGTLean/Examples/OneLink/HaarIntegral.lean`, `HaarMoment.lean`, `Weingarten.lean` (leading term of the `SU(N)` Weingarten function, correcting a conjectured asymptotic) | proved |
| Character expansion as such: only for the Itzykson–Zuber pair correlator (`LGTLean/Examples/OneLink/SchurCorner.lean`, `PairCorrelator.lean`). There is no general character expansion of the Wilson plaquette weight `exp(β Re χ)` with Bessel-type coefficients as a tensor. The transfer-matrix limit is explicitly "proved in a different way, without the expansion in characters" (`LGTLean/Models/TransferMatrix/TransferLevels.lean`, docstring) | absent in general form |
| **Scope restriction:** the winding-sum theorem uses the eigenvalue (Weyl) representation of the `SU(N_c)` average; the Weyl integration formula is not proved (`LGTLean/Euclidean/WindingSums.lean`, docstring) | flagged by the authors |

### 2.3 Strong-coupling gap and confinement (Kogut–Susskind, uniform in volume)

All are perturbative-in-`1/g⁴` results at fixed lattice spacing, proved through one general theorem
(2.4). Conditions are explicit.

| Statement | Lean name, location | Status |
|---|---|---|
| `SU(N)`, `N ≥ 2`, untruncated, with magnetic term, any lattice satisfying `IsSquareLattice Λ plaq m` (hypercubic torus `L ≥ 4` and open lattice in `d ≥ 2` with `m = d−1`): if `320 e N² m ≤ (N²−1) g⁴` then mass gap `≥ 4δ`, `δ = (g²/2)C_F − 16 e N m/g² ≥ (4/5)(g²/2)C_F`, and a static quark–antiquark pair at distance `R` costs between `δR` and `(g²/2)C_F R` | `LGT.YangMills.strongCoupling_specialUnitary` (`LGTLean/Models/YangMills/ClassicalStrongCoupling.lean:228`) (sig). `HasMassGap` is a structure with four fields: min–max values, gapped self-adjoint operator on the closure of the invariant algebraic states, and on the physical `L²` space if the representation is faithful (`LGTLean/Models/YangMills/PhysicalHamiltonian.lean:331-341`); `HasLinearPotential` at `:349` | proved |
| Same for `U(N)` (`320 e m ≤ g⁴`), `SO(N)`, `Sp(N)`, and any compact matrix group with a link gap `c` (`160 e N m ≤ c g⁴`) | `strongCoupling_unitaryGroup` (`:250`), `strongCoupling_compactSymplectic` (`:188`), `hasMassGap_specialOrthogonal`, `hasMassGap_of_hasLinkGap` (`PhysicalHamiltonian.lean:383`) | proved |
| `SU(2)` in the representation basis, uniform in volume **and spin cutoff**: torus `(ℤ_L)^n`, `L ≥ 4`, `n ≥ 2`, `g⁴ ≥ (6250/3) e (n−1)` | `LGT.SU2Lattice.Untruncated.hypercubic_massGap_and_linearConfinement` (`LGTLean/Models/SU2Lattice/Confinement.lean:167`) | proved |
| Compact QED (`U(1)`), fluxes `|l| ≤ M` or untruncated, `(ℤ_L)^D`, `g⁴ ≥ 40 e (D−1)`: unique ground state, gap `≥ 4δ`, linear confinement; exact gap `2g²` of `H_E` on the 2D torus | README.md:95, 229; `LGT.StrongCouplingU1.isLeast_strongCoupling_gap` (`LGTLean/Examples/StrongCouplingU1Gap.lean:307`) | proved |
| `ℤ₂`: `|β| ≤ (2/5)κ` gives a unique gauge-invariant ground state and gap `≥ 8(κ−|β|)` on every torus `L ≥ 4`, open rectangles and open hypercubic lattices | `LGT.Z2.hasGroundStateGap_torus` (`LGTLean/Examples/Z2Square/StrongCouplingGap.lean:164`), `hasGroundStateGap_hypercubicOpen` (`:231`) | proved |
| Every finite gauge group, `2(γ+8C)|β|d³ ≤ γ²`: gap `≥ 4(γ − 8C|β|d³/γ)` (Kirkwood–Thomas method) | `LGT.GroupElement.hasGroundStateGap_torus` (`LGTLean/Models/PureGauge/StrongCouplingGap.lean:473`), `hasGroundStateGap_hypercubicOpen` (`:616`) | proved; `docs/mass_gap.md:153-155` still lists "finite nonabelian groups" as left for the Stage-12 form with the general theorem |
| Spin-gauge (quantum-link-like) model uniform in the spin `ℓ`, and its convergence to compact QED with rate `O(1/ℓ²)` | `LGT.SpinGauge.hypercubic_strongCoupling` (`LGTLean/Examples/SpinGaugeStrongCoupling.lean:193`), `isBigO_gap_sub` (README.md:209-211) | proved |
| With dynamical fermions: unique vacuum and gap with massive staggered fermions; heavy fermions; massless quarks at strong coupling (two vacua and a gap); small masses | README.md:184, 262, 295, 312-313 | proved, strong coupling |
| Infinite volume `ℤ^d`, `d ≥ 2`: for `SU(N)` with `320 e N²(d−1) < (N²−1) g⁴` the vacuum exists and is unique as the limit of finite lattices, the Hamiltonian is self-adjoint with gap `g²(N²−1)/(5N)`, and `4δ` on the gauge-invariant sector; also `U(N)`, `SO(N)`, `Sp(N)`, compact QED | `LGT.YangMills.hasInfiniteVolumeVacuum_specialUnitary` (`LGTLean/Models/YangMills/InfiniteVolumeClassical.lean:80`), `LGT.CompactQED.existsUnique_isInfiniteVolumeLimit_hypercubic` (`LGTLean/Examples/CompactQEDHypercubicLimit.lean:165`) (README.md:204, 208, 230) | proved |
| Glueballs: isolated one-particle band for `SU(N)`; `SU(2)` mass gap on `ℤ^D` to second order, `|m − (3a + (7/15 − (16D−24)/21)(2 Re β)²/a)| ≤ K θ³/a²`; `SU(3)` to first order; `SU(N)` to leading order | `LGT.YangMills.exists_glueball_dispersion` (`LGTLean/Examples/GlueballDispersion.lean:266`), `exists_mass_gap_second_order` (`LGTLean/Examples/GlueballMass.lean:117`) (sig), `exists_mass_gap_three` (`LGTLean/Examples/GlueballSplittingInfinite.lean:215`), `exists_mass_gap_specialUnitary` (`LGTLean/Examples/GlueballMassUnitary.lean:49`) | proved; constants `x₀`, `K` existential |

Coupling range: every result above needs `g⁴` larger than an explicit multiple of `e(d−1)`
(equivalently `|β|/a` small). None reaches intermediate or weak coupling for a nonabelian group.

### 2.4 The general theorem behind 2.3 (no gauge theory)

`LGT.ProductVacuum.IsWeakPerturbationIn.exists_isDressedVacuum`
(`LGTLean/Reduction/ProductVacuum/Gap.lean:608`) (sig), with the column-sum case
`IsWeakPerturbation.exists_isDressedVacuum` (`:627`): for `H = Σ_e ε_e + Σ_p V_p` with one-site
energies `0` on the site vacuum and `≥ Δ` elsewhere, terms on at most `k` sites, at most `d` terms
per site, block norm at most `v`, and `2 e v d (k+1) ≤ Δ`, `H` has a simple eigenvalue `E₀` whose
eigenvector has vacuum component one, and every other eigenvalue has real part
`≥ Re E₀ + (Δ − 2 e v d) n`, `n` the least number of excited sites in the charge sector. Constants
are independent of the number of sites, of the local dimension (which may be infinite via cutoff
limits) and of the number of terms. Fermionic exchange factors are allowed; no Hermiticity is
needed. Method: Yarotsky's weak perturbations of product ground states (arXiv:math-ph/0412040), as
a coupled-cluster ansatz `ψ = e^T|o⟩`. Fully proved.

### 2.5 Confinement, Wilson loops, area law

| Statement | Lean name, location | Status |
|---|---|---|
| Area law for Wilson loops in the strong-coupling vacuum of the untruncated Kogut–Susskind Hamiltonian, `d ≥ 2`: `SU(N)` with `ρ = 320 e N²(d−1)/((N²−1)g⁴) < 1`, `|⟨W⟩| ≤ 2N (√2 e^{1/4})^{2(R+S)} ρ^{RS}` for an `R × S` rectangle, in infinite volume and on finite open lattices; also `U(N)` and groups with a scalar central element `ζ ≠ 1`. Upper bound only | `LGT.YangMills.wilsonLoop_area_law_specialUnitary` (`LGTLean/Models/YangMills/WilsonLoopAreaLaw.lean:311`), `IsInfiniteVolumeVacuum.wilsonLoop_area_law` (`:231`) (README.md:205) | proved |
| Static potential at **every** coupling for groups containing the scalar phases (`U(N)`): `E(x,y) ≥ E₀ + (g²/(4N)) Σ_{k<R} 1/A_k`; in `d = 2`, `≥ (g²/(32N)) log(2R+1)`; linear on a torus of fixed width; bounded in `d ≥ 3` | `LGT.YangMills.groundEnergy_add_sum_cut_le_quarkPair` (`LGTLean/Models/YangMills/CoulombLowerBound.lean:327`), `groundEnergy_add_log_le_squareTorus_unitary` (`LGTLean/Models/YangMills/PlanarConfinement.lean:156`); `docs/mass_gap.md:217-240` | proved; not `SU(N)` |
| String tension of `SU(N)` at most `(g²/2)C_F` at every coupling (upper bound) | README.md:214 | proved |
| 2D `ℤ₂`: gap in both phases with area law for `κ ≥ 3600|β|` and perimeter law for `β ≥ 3600|κ|`, uniform in the open rectangle | `LGT.Z2.gap_and_wilsonLoops` (`LGTLean/Examples/Z2Square/WilsonLoops.lean:960`) (README.md:207) | proved |
| 2D `ℤ₂` phase diagram on the torus: one number `l > 0` with topological order iff `a < l|β|`, linear confinement for `a > l|β|` | `LGT.Z2.exists_topologicalOrder_iff` (`LGTLean/Examples/Z2Square/CriticalPoint.lean:213`) (sig), `exists_sharp_phases` (`LGTLean/Examples/Z2Square/PhaseDiagram.lean:478`) | proved; `l` existential, not computed; the gap in the zero-flux sector for all `a > l|β|` is open (`mission.yaml`, task `lgt-z2-gap-range`) |
| Deconfinement at positive temperature: `SU(N)` electric Hamiltonian and with the magnetic term; no deconfinement for `U(N)` in 2D; compact QED in `d ≥ 3` with a Coulomb phase and one critical coupling; finite groups; one sharp transition for `ℤ₂` | README.md:270-276, 291-292; `LGT.YangMills.exists_deconfinement_temperature` (`LGTLean/Examples/MagneticDeconfinement.lean:227`) | proved |
| Entanglement area laws and PEPS approximations of ground states: unconditional at strong coupling (`SU(N)`, every `d`, explicit constants, README.md:310-318); **conditional on a gap on the gauge-invariant states** at every coupling (README.md:238-258, 323). The hypothesis is displayed in the signature and name (`…_of_physical_gap`) | e.g. `LGT.YangMills.IsLinkBasis.exists_hasInvariantPEPS_of_physical_gap`, `exists_hasInvariantPEPS_specialUnitary` (`LGTLean/Examples/CompactGroupPEPS.lean:344`) | as stated |

### 2.6 Gaps at every coupling

| Statement | Lean name, location | Status |
|---|---|---|
| **Heat-bath Hamiltonian** `Σ_e (1 − E_e)` of the 2D Wilson weight, any finite group `G` (abelian or not), any positive class function `w` (in particular `exp(β Re tr ρ)` for every real `β`): there is `γ > 0` with gap `≥ γ` on every `L₁ × L₂` torus, `L₁, L₂ ≥ 2`, ground space spanned by `√W`; and for rectangles with any boundary condition | `LGT.exists_forall_isGapped_torus` (`LGTLean/Gauge/TorusHeatBathGap.lean:474`) (sig), `exists_forall_isGapped_torus_wilson` (`:487`), `LGT.exists_forall_hasHeatBathGap_region` (`LGTLean/Gauge/PlanarHeatBathGap.lean:332`) | proved. This is a frustration-free Glauber-type operator, **different from Kogut–Susskind** beyond first order in `β` (`docs/mass_gap.md:43-58`); `γ` is existential and very small; compact groups not done (`docs/mass_gap.md:133`) |
| Proof ingredients: Migdal's recursion (integrating the links inside a rectangle gives a convolution power of the plaquette weight) and Doeblin convergence of convolution powers, a two-region estimate, bisection over scales | `sum_rectangle_eq_convPow` (`LGTLean/Gauge/RectangleIntegration.lean:157`), `LGT.ConvolutionPower.abs_convPow_succ_sub_one_le` (`LGTLean/Net/ConvolutionPower.lean:155`), `LGTLean/Net/{ConditionalProjection,OverlapMixing,HeatBath}.lean` | proved |
| Transverse-field Ising model with couplings of any sign: gap at least that of the ferromagnet | `LGT.Ising.graphMatrix_gap` (README.md:285) | proved |
| `ℤ_N` topological phase at weak coupling (`96 e |λ| ≤ …`), uniform in volume | README.md:247-248 | proved; perturbation of the weak-coupling fixed point for a finite abelian group, not an RG argument |

### 2.7 Euclidean formulation, transfer matrix, reflection positivity

| Statement | Lean name, location | Status |
|---|---|---|
| Transfer matrix of anisotropic `SU(N)` lattice gauge theory in temporal gauge on any finite graph, as an integral operator on `L²(SU(N)^L)` with Gauss law; its max–min values; `(1−T)/τ` as potential plus kinetic form | `LGT.TransferMatrix.transferKernel`, `transferEigenvalue`, `transferEigenvalue_eq` (`LGTLean/Models/TransferMatrix/TransferForm.lean:308`) | proved |
| Hamiltonian limit: for the Wilson temporal weight with `β_t = N/(κτ)`, `−(1/τ) log λ_k(T_τ) → κ ·` (k-th level of the Kogut–Susskind Hamiltonian) as `τ → 0`, for every `k` | `LGT.TransferMatrix.tendsto_transferEigenvalue_wilson` (`LGTLean/Models/TransferMatrix/TransferLevels.lean:494`) (sig), general weights `tendsto_transferEigenvalue` (`:456`), `isTemporalWeight_wilson` (`LGTLean/Models/TransferMatrix/TemporalWeight.lean:187`) | proved. Scope restrictions stated by the authors: min–max values over real functions, no rate, no matter, no operator convergence, and "that the max–min values are the eigenvalues of the operators is not formalized"; fixed finite spatial lattice |
| Reflection positivity of spin models of a positive kernel (including the heat kernel of a compact group) | `LGT.IsLinkKernel.reflection_positive` (`LGTLean/Net/KernelReflection.lean:351`) | proved |
| Reflection positivity for systems embedded in two halves (cut links), with fermions; split links; chessboard estimates; Peierls argument on the torus | `LGT.trace_exp_nonneg_of_intertwines` (`LGTLean/Net/ReflectionTransfer.lean`), `LGTLean/Net/{ReflectionPositivity,Chessboard,ReflectionMaximum,TorusReflection,TorusPeierls}.lean`, `LGTLean/Realization/SplitLink.lean` | proved |
| Long-range staggered order of massless quarks at strong coupling and low temperature | `LGT.YangMills.IsQuarkLinkBasis.exists_staggered_order_of_reflectionPositive` (`LGTLean/Examples/MasslessStaggeredOrder.lean:76`) (sig) | **conditional**: hypothesis `IsTorusReflectionPositive (stateDistribution occupation p ψ)` in the signature (README.md:265) |
| Osterwalder–Seiler reflection positivity of the Wilson action in the Euclidean lattice theory, the Euclidean transfer matrix gap from correlation decay, Euclidean strong-coupling cluster expansion | — | **not formalized**. "Osterwalder" appears only in attributions in 6 files. Stage 14 of `docs/plan.md:336-343` and `docs/mass_gap.md:157-205` list these as targets |
| Orbifold lattice: infinite-mass limit is the Wilson theory with error `O(1/m²)` (Euclidean, fixed lattice) | `comparator/OrbifoldLimit/`, `LGTLean/Models/Orbifold/` | proved |

### 2.8 Duality

| Statement | Lean name, location | Status |
|---|---|---|
| Wegner duality: `ℤ₂` gauge Hamiltonian ↔ transverse-field Ising, isomorphism onto the gauge-invariant subspace on open rectangles; on the torus sector by sector with twisted boundary conditions | `LGT.Z2.hamiltonian_comp_dualityMap` (`LGTLean/Examples/Z2Square/Duality.lean:294`), `range_dualityMap` (`:329`), `torus_exists_physical_eigenvector_iff` (`LGTLean/Examples/Z2Square/TorusDuality.lean:519`) (README.md:100-101) | proved |
| Flux duality for abelian groups; `Examples/WegnerDual/`, `Examples/ClusterDuality/`; magnetic ground space of a finite group equals that of the quantum double | `LGTLean/Reduction/FluxDuality.lean:205`; README.md:104 | proved |
| Strong-coupling dual weights of Yang–Mills (`LGTLean/DualWeights/`) | negative-weight results | proved (not read in detail) |

### 2.9 Tensor-network formulations

| Statement | Lean name, location | Status |
|---|---|---|
| Classification of MPS with local (gauge) symmetry (Kull–Molnár–Zohar–Cirac, arXiv:1708.00362) | `LGT.MPS.exists_unitary_projectiveRepresentation_of_gauge_invariant` etc. (README.md:82-93) | proved |
| Gauge-invariant PEPS in the representation basis; untruncated `U(1)` and `SU(2)` PEPS, normalizability criteria; gauged (Gaussian) fermionic PEPS for any compact group with transfer operators for Wilson loops; every gauge-invariant PEPS has symmetric tensors | `LGT.PEPS.RepBasis.gpeps_invariant`, `LGT.PEPS.U1.memℓp_integerState_iff`, `LGT.FermionicPEPS.expect_wilsonLoop_eq_sweep` (README.md:111-117, 169-178, 316) | proved |
| Ground states at strong coupling are tensor networks to any accuracy (`SU(N)`, every `d`, untruncated Hamiltonian, `800 e (D−1)(6D−5) N λ ≤ g⁴ C_F`) | `LGT.YangMills.exists_groundVector_network_hypercubic` (`LGTLean/Examples/CompactGroupExpansionPEPS.lean:610`) (README.md:311) | proved |
| Thermal states are tensor networks without a cutoff, at every coupling and temperature, with bond-dimension bounds | `LGT.YangMills.IsLinkBasis.exists_thermal_network` (`LGTLean/Examples/CompactGroupThermalNetwork.lean:200`), `exists_thermal_network_specialUnitary` (`:441`) (README.md:253) | proved |
| Tensor **renormalization** (TRG, HOTRG, TNR), coarse-graining maps on tensors, fixed-point tensors | — | **absent**. The words occur in 4 unrelated files |

## 3. Docs: conjectures, plan, "Waves", comparator

**`docs/plan.md`** (4690 lines): architecture, conventions and Stages 0–17 (`:170-495`), then a
Status section (`:578-`) with 657 checked items and about 60 open `[ ]` items. Stages 11–16 are the
gap programme: 11 (2D heat-bath gap at every coupling, done for finite groups), 12 (strong-coupling
gap, done except the general-theorem form for finite nonabelian groups), 13 (untruncated `L²`
theory and infinite volume, done at strong coupling), 14 (Euclidean formulation: decay of
correlations after Shen arXiv:2611.39042, reflection positivity, transfer-matrix gap, "the
finite-size criterion by doubling, with certified seeds in dimension three", the Hamiltonian as
anisotropic limit — only the last item has a theorem, section 2.7), 15 (continuum limit: 2D
heat-kernel action; in higher dimensions only theorems that display their open hypothesis),
16 (Yang–Mills at strong coupling, done).

**`docs/mass_gap.md`** (265 lines) is the document closest to the present project. Its section 4
names the targets not yet done: 4.1 decay of correlations for finite groups with `⌊n/2⌋` arbitrary
couplings; 4.2 from decay to a transfer-matrix gap by reflection positivity; 4.3 "Purity doubling
for an arbitrary positive transfer operator, then for the lattice in dimension three and four. The
criterion is a theorem; the seed, one inequality on one finite box, is its hypothesis"; 4.4 seeds
for `ℤ₂` and small nonabelian groups in dimension three "with a certificate checked by the kernel
(`native_decide` is not allowed)", and the remark that an `SU(2)` seed in dimension three beyond
strong coupling "would replace the computer hypotheses of hexagon:2612.00919 by a proof; its size
is not estimated" (`docs/mass_gap.md:176-196`). Section 7 states what is not claimed: with
asymptotic freedom the lattice gap must vanish like `exp(−const/g²)` and nothing here addresses
the continuum (`:255-260`). Section 1 is a table of third-party gap claims with their open
hypotheses (`:12-22`).

**`docs/conjectures/`** (115 entries, index `README.md`, 236 lines): a register of claims the
literature states as conjectures or without proof, from a sweep of 847 abstracts. Sections:
Settled (`:14`), Settled or partly settled in LGTLean (`:44`), in QICLean (`:122`), In work
(`:143`), Notes on the area law (`:147`), Candidates (`:215`). Open candidates relevant here:
"Wilson's area law for loops at every coupling, mass gap and continuum limit in four dimensions
… Out of reach of the methods here"; the Ising bootstrap conjecture (reflection positivity plus
spin-flip equations converge, arXiv:2206.12538) — open; twist-reflection positivity in lattice
Yang–Mills (arXiv:2502.14421) — "partly settled on paper and numerically, not in Lean".
`mission.yaml` lists three formal tasks (`ℤ₂` two-field phase diagram, quark-crystal wall, `SU(3)`
seventh Casimir) and one open problem (uniform zero-flux gap of 2D `ℤ₂` for all `a > l|β|`, sharper
bounds on `l`, second-order `SU(3)` glueball energies).

**"Waves".** The word occurs in the repository only in the single commit message ("sync Waves
86-93 results … (Wave 94)"). No file defines it. Inference, not a documented fact: Waves are
numbered batches of (agent) work merged into `main`, of which 94 had happened by 2026-12-27; the
history was squashed, so the per-Wave content cannot be recovered from this checkout.
`docs/conjectures/README.md` uses "session N" for something similar.

**`comparator/`** (`comparator/README.md`): nine results judged new, each restated in the format of
`lake comparator`. `Challenge.lean` imports Mathlib only, defines everything it uses and has `sorry`
proofs on purpose; `Solution.lean` repeats the definitions and derives the statements from the
library; `comparator.json` permits only `propext`, `Quot.sound`, `Classical.choice`. The tool checks
that both files state the same theorems and that the solution uses only these axioms. The nine:
`PhysicalDimension`, `TruncatedU1Chain`, `UniformControl`, `QuantumLinkScars`, `OrbifoldLimit`,
`NoncompliantProtection`, `OneLinkLargeN`, `Linearization`, `CompactQEDAreaLaw`. **None of the
strong-coupling gap theorems of section 2.3 is in `comparator/`**; of the gap-related results only
`CompactQEDAreaLaw` is, and it is conditional on the gap (area law "given the gap"). I did not find any other audit document or a stored `#print axioms` output
(the project forbids per-theorem `#print axioms` files, `CLAUDE.md` "No Lean test fixtures").

## 4. Infrastructure reusable for rigorous tensor RG

| Need | What exists | Formal status and limits |
|---|---|---|
| Polymer / cluster expansion convergence (Kotecký–Preiss) | `ManyBody.sum_connected_prod_le` (`LGTLean/Net/PolymerSums.lean:234`): if `Σ_{γ∋e} v_γ e^{β|J_γ|} ≤ β` for every site then the sum over connected sets at a site is `≤ e^β − 1`. Hard-core gas: `IsSmallActivity.gasPartition_ne_zero` (`LGTLean/Reduction/ProductVacuum/HardCoreGas.lean:232`) and `norm_gasPartition_le_mul_exp` (`:274`), ratio of partition functions bounded by the activities that differ, uniformly in the volume. Polymer sum = gas of disjoint sets: `polymerSum_eq_gasPartition` (`LGTLean/Reduction/ProductVacuum/PolymerGas.lean:155`) | Proved, gauge-theory-free, complex activities allowed. "No series is expanded and no logarithm is taken": there is **no** convergent expansion of `log Z` with the Ursell-function form of Kotecký–Preiss; the criteria are of that kind and give `Z ≠ 0` and ratio bounds. For `log Z_L = L f + O(e^{-L/ξ})` one would add the logarithm oneself |
| Truncating a polymer expansion by cluster size with a relative error | `ManyBody.exists_mul_eq_truncated_sum` (`LGTLean/Net/PolymerTruncation.lean:285`): for nilpotent `τ_γ` in a commutative seminormed ring, error `≤ exp(Σ_{C connected, size > M} Π 2ν(τ_γ)) − 1`. Applied to ground vectors: `LGT.ProductVacuum.norm_truncatedVacuum_sub_le` (`LGTLean/Reduction/ProductVacuum/PolymerExpansion.lean:599`), relative `ℓ²` error `≤ exp((e^{1/(2k)}−1)|E| λ^{-(M+1)}) − 1` | Proved |
| Cluster expansion of Gibbs operators as tensor networks | `ClusterExpansion.norm_trace_mul_exp_sub_truncatedGibbs_pow_le` (`LGTLean/Net/ThermalCluster.lean:98`): `‖e^{-βH} − ρ_l(β/n)^n‖₁ ≤ (exp(nN2^{-l})−1) tr e^{-βH}`, independent of the norm of the on-site part, also on a symmetry subspace. `ManyBody.exists_hasOperatorNetwork_truncatedGibbs` (`LGTLean/Net/ThermalNetwork.lean:547`): bond dimension `≤ 1 + (Δ+1) l max(1,Δ²)^l D₀^{2ql}`. `ManyBody.exists_network_gibbs_of_commute` (`:649`) | Proved; Hastings' construction (arXiv:cond-mat/0508554). High-temperature in the sense `β/n` small per factor. Direct input for "thermal MPO with rigorous truncation bounds" |
| Truncation of representation sums / infinite local dimension with error bounds | `ManyBody.IsDiagonalAddTerms.minMaxValueOn_cutoff_le` (`LGTLean/Net/CutoffSpectrum.lean:403`): `μ_k ≤ μ_k(p) ≤ μ_k + v²/(Λ − v − μ_k)`; monotone convergence `tendsto_minMaxValueOn_cutoff` (`:163`); faster-than-polynomial decay in `LGTLean/Net/CutoffDecay.lean`; thermal versions `LGTLean/Net/ThermalCutoff.lean`, `LGTLean/Reduction/ThermalNetworkCutoff.lean`; uniform heat-kernel sums over representations `LGT.RepFunctions.limitKernel` | Proved, for Hamiltonian spectra and Gibbs states. Not for a Euclidean tensor obtained from a character expansion (no such tensor is defined) |
| Norms on infinite-dimensional tensors | Block norm `Σ_I ‖P_I f‖_p` and site norm `sup_e Σ_{I∋e} |I| ‖P_I T‖_p` on functions of configurations (`LGTLean/Reduction/ProductVacuum/BlockNorm.lean`, `ExcitationNorm.lean`, `ClusterEquation.lean`), `ℓ¹` operators (`L1Operator.lean`), cut/trace norms across a cut (`CutNorm.lean`), `ConfigL2` Hilbert spaces with infinitely many states per site, normalizability of infinite-bond PEPS (`LGT.PEPS.U1.memℓp_integerState_iff`) | Proved. These are norms for states and dressings, not Banach spaces of translation-invariant tensors with a symmetric-fixed-point structure as used in rigorous TRG (Kennedy–Rychkov) |
| Contraction / fixed-point arguments | The cluster equation is solved by **Brouwer's theorem** on a ball mapped into itself (`brouwer_fixedPoint_compactConvex_of_finiteDimensional`, `LGTLean/Reduction/ProductVacuum/ClusterEquation.lean:740`, from `QICLean.Analysis.FixedPoint.CompactConvexFixedPoint`); uniqueness is proved afterwards (`IsDressedVacuum.unique`). The Banach fixed-point theorem / `ContractingWith` is used in only two files (`LGTLean/Net/DrivenEvolution.lean`, one in `Examples/OneLink/`) | No RG map, no contraction around a high-temperature or low-temperature fixed point, no stable-manifold argument |
| Migdal recursion (exact RG in 2D) | `sum_rectangle_eq_convPow` (`LGTLean/Gauge/RectangleIntegration.lean:157`) and Doeblin contraction of convolution powers `abs_convPow_succ_sub_one_le` (`LGTLean/Net/ConvolutionPower.lean:155`): `|w^{*(n+1)}(g) − 1| ≤ (1−c)^n max|w−1|` | Proved for **finite** groups only, used for the 2D heat-bath gap. This is the one place where a recursion in scale with a contraction estimate is formalized |
| Transfer operators | `LGTLean/Net/TensorNetwork/Transfer.lean`, `LGTLean/Net/TransferMixing.lean` (entrywise mixing bounds independent of the number of coordinates), `LGTLean/Net/TrialTransfer.lean`, `LGTLean/Net/ReflectionTransfer.lean`, `LGTLean/Models/TransferMatrix/` | Proved; Perron–Frobenius-type statements exist (`LGTLean/Net/PositiveEigenvector.lean`, `SimpleTopEigenvalue.lean`, `LGTLean/Reduction/PositiveGroundState.lean`; 11 files mention Perron or Birkhoff) but were not read; whether any gives a quantitative ratio bound for the subleading eigenvalue is unverified |
| Reflection positivity and chessboard | section 2.7 | Proved for kernels, split links, tori; no Osterwalder–Seiler statement for the Wilson action |
| Perturbation theory with remainders | Schrieffer–Wolff at every order in Banach algebras and for unbounded operators, local version on infinite lattices (`LGTLean/Net/SchriefferWolff/`, `LocalSchriefferWolff/`; README.md:119-133) | Proved; 36k lines |
| Kernel-checked certificates | `LGTLean/SubsetMethod/Certificates.lean` (polynomial positivity by `ring` after computer algebra); `docs/conjectures/charge_sector_certificates.json` | Small scale. No interval arithmetic or large numerical seed checked in the kernel was found |

For the three candidate targets:

- **Mass gap from strong to weak coupling (Meurice roadmap).** The strong-coupling end is done in
  the Hamiltonian formulation in every dimension and in infinite volume. Missing in Lean: the
  Euclidean Wilson theory as a tensor network from the character expansion, any coarse-graining
  map, truncation bounds for it, reflection positivity of the Wilson action, a transfer-matrix gap
  from a finite computation, and the purity-doubling criterion in this library (planned,
  `docs/mass_gap.md:176-196`; a version exists in the CertifiedGaps repository). The Hamiltonian
  limit of the transfer-matrix levels (2.7) is the bridge between the two formulations but has no
  rate and is on a fixed finite lattice.
- **Rigorous tensor RG for 2D Ising.** Nothing specific. Reusable: polymer calculus, norms, Wegner
  duality and the Ising-with-twisted-boundary spectra used for `ℤ₂` (`LGT.Ising.exists_low_spectrum`).
- **Rigorous DMRG certificates.** Reusable: thermal networks with trace-norm error and bond
  bounds, cutoff error bounds, MPS/PEPS layers through TNLean. No certificate checker for a
  variational state.

## 5. Toolchain

- Lean `leanprover/lean4:v4.37.0-rc2` (`lean-toolchain`).
- Single `require`: TNLean, `https://github.com/LionSR/TNLean.git` at
  `b7da9f6b8819498da191d7a52c8c09d7ff906081` (`lakefile.toml`).
- Inherited through TNLean's manifest (`lake-manifest.json`): QICLean
  `126599d8cadc4d6956d700011d321188772946dc`; Mathlib `0c200c9b54fe785fbaeea52be8f47c60245788bc`
  (input rev `v4.37.0-rc2`); cslib `132257dfc468b6799b1f5fd7613e2a268df7adb3`; `LionSR/Brouwer`
  (package name `Gametheory`) `4e1855b570c86d410a93fba6a9cc3b90284041aa`; checkdecls; and Mathlib's
  own dependencies (not listed here).
- Lean options: `relaxedAutoImplicit = false`, `maxSynthPendingDepth = 3`,
  `weak.linter.mathlibStandardSet = true`, `allowNonModules = true`.
- Second library `LGTComparator` (`srcDir = "comparator"`, not a default target).
- Policy: no `sorry`, `axiom`, `native_decide`, `admit`, `unsafeCast` (`CLAUDE.md`, enforced by a
  grep in CI). QICLean and TNLean have no prebuilt cache; a first build compiles their imported
  modules.

## 6. What could not be verified

1. **Compilation.** No `.lake/` in the checkout and no build was run, as instructed. That the
   1.2M lines compile against the pinned dependencies, and the axiom footprint of any theorem, are
   taken from the project's CI policy and the textual absence of `sorry`/`axiom`/`native_decide`.
2. **QICLean, TNLean, Brouwer.** Not present locally. Their own `sorry`/axiom status was not
   checked; LGTLean theorems depend on them (for example Brouwer's fixed-point theorem behind every
   strong-coupling gap theorem of section 2.3).
3. **Faithfulness of statements.** Signatures were read for the entries marked (sig) only. For the
   rest, the description follows the docstring and the README row; whether definitions such as
   `IsSquareLattice`, `IsLinkBasis`, `IsInfiniteVolumeVacuum`, `HasTopologicalOrder`,
   `IsUniformStrongCoupling` say what their names suggest was not audited. `comparator/` does this
   audit for nine results only, and none of the strong-coupling Yang–Mills theorems is among them.
4. **Vacuity.** Several theorems are existential in their constants (`γ`, `l`, `x₀`, `K`) or take a
   structure hypothesis (`IsColourBasis T`, `IsLinkBasis …`). I did not check that every such
   hypothesis is shown to be satisfiable, although the classical-group corollaries
   (`strongCoupling_specialUnitary`) take only a Haar probability measure and a colour basis.
5. **"Waves".** Undefined in the repository; see section 3.
6. **The owner's claim that far more is proved than the READMEs say.** The `README.md` of this
   checkout is 236 kB with about 260 result rows and was synced in the last commit, so it is not
   far behind; the short Scope paragraph at its top (`README.md:19-37`) and `CLAUDE.md` do
   understate the content. I did not compare the 46,897 declarations against the README rows.
7. Keyword searches (character expansion, Kotecký, renormalization, purity, Perron–Frobenius) were
   by `grep`; a construction under another name can have been missed.
