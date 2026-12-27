# Literature survey: numerical renormalization methods that prove theorems

Compiled 2026-12-27. Scope: (A) Meurice's tensor-RG roadmap for the Yang–Mills gap, (B) rigorous
tensor RG, (C) rigorous DMRG and a-posteriori certificates, (D) adjacent computer-assisted and
formalized work, (E) the 2026 Yang–Mills landscape, and a closing list of openings.

Evidence labels used throughout:

- **FETCHED**: I downloaded the arXiv abstract page and/or PDF and read the quoted statement there.
- **INDEX**: taken from a Delphi.science index record (title, author, summary) and not opened at
  the source. Treat as a pointer, not as a checked claim.
- **UNVERIFIED (memory)**: not fetched in this session.

Statements in quotation marks are verbatim from the fetched source. Everything else is paraphrase.
Section headings "Inference" mark my own reading, not the papers' claims.

---

## A. Meurice, arXiv:2612.06189

**Bibliographic data (FETCHED).** Yannick Meurice (University of Iowa), "Roadmap for proving the
Yang–Mills gap with the Tensor Renormalization Group", arXiv:2612.06189v1 [hep-lat; cross-listed
hep-th, math-ph], submitted 3 Dec 2026, 7 pages, 2 figures, "comments welcome". The ID resolves
to exactly the paper described in the task. The acknowledgments state that Claude (Anthropic)
assisted with the strong-coupling expansion, the partition-function zeros, and text polishing.

**What kind of paper it is.** A short perspective. It contains no theorem, lemma, or error bound.
Its claim is that TRG "provides a conceptual framework that physicists and mathematicians can use
to attempt to prove rigorously the existence (or absence) of an energy gap".

**The roadmap, in the paper's order.**

1. *Exact tensor reformulation.* Character-expand the Boltzmann weights of the lattice model
   (nonlinear sigma model with link action, or Wilson gauge action), integrate the fields exactly
   by orthogonality, and obtain `Z = Tr ∏ Tensors` with discrete representation labels.
2. *Convergence of the sums over representations.* "The convergence of the sums needs to be
   proven in order to state that the two expressions are identical". The paper says: "We believe
   that the convergence can be established easily for small β, but the convergence for β → ∞ may
   require special care." Not proved.
3. *Analyticity and regularity (OS0, OS1).* With site sources (O(3)) or local plaquette-coupling
   variations (SU(2)), the tensor entries are "products of entire functions with growth not
   faster than exponential"; these "may be used to prove" OS0 and OS1 at finite volume and
   finite β. Not proved.
4. *Transfer matrix on a Hilbert space.* Single out a time direction, `Z = Tr T^{N_τ}`; `T` is an
   MPO whose vertical legs carry all representations (the "electric" Hilbert space). For gauge
   theories the network has alternating electric and magnetic layers.
5. *Positivity and ergodicity (OS3, OS4), and the gap.* With `λ_0 > λ_1` the two largest
   eigenvalues of `T`, `m_gap = −ln(λ_1/λ_0)`. One wants all eigenvalues positive and `λ_0`
   non-degenerate. "At strong coupling, in other words small enough β, this is an easy task."
6. *Limits where the gap is obvious.* Switch off spatial couplings: decoupled rotors (sigma
   model) or the electric Hamiltonian with Gauss's law (gauge theory); turn the spatial terms
   back on perturbatively. Worked example (appendix): 2D O(3),
   `m_gap ≃ −ln(β/3) − (2/3)β + (1/15)β² + …`.
7. *Truncation and coarse graining of the transfer matrix.* Truncate to `ℓ ≤ ℓ_max`, then
   "partial coarse graining followed by SVDs", iterated in a translation-invariant way (Fig. 1).
   "If this procedure can be repeated controllably, this provides a way to handle exponentially
   large systems."
8. *Continuum limit with asymptotic freedom.* Follow the gap to large β, where the lattice
   spacing is exponentially small (two-loop formula for SU(2) with `β = 4/g²`; doubling `a`
   lowers β by `(11/3π²) ln 2 ≃ 0.257`). Euclidean invariance (OS2) is deferred to this step.
9. *Fisher-zero criterion (the paper's distinctive proposal).* TRG evaluates `Z` at complex β.
   Since `Z(β) = Σ_j λ_j^{N_τ}`, a zero needs at least two eigenvalues of similar modulus; zeros
   pinching the real axis would force degenerate real eigenvalues, "a gapless situation". Hence
   "the presence of a gap could be established by showing that the zeros of the partition
   function do not pinch the real axis when the volume becomes infinite."
10. *First practical test: 2D O(3).* Numerical TRG on a ring with `L = 32`, `ℓ_max = 3`, bond
    dimension 32–96 ("under progress", ref. [46], Akiyama and Meurice, not yet available);
    locate Fisher zeros up to `L = 64` and test the asymptotic-freedom prediction: the real part
    of the lowest zero shifts by `ln 2/2π ≃ 0.110` per doubling of `L`, the imaginary part tends
    to a nonzero constant. Contrast: for O(2) the lowest zero approaches the real axis (BKT).

**Proved versus conjectured.** Nothing is proved. Items 1 and 4 are standard exact
reformulations; item 6 is a low-order strong-coupling computation; items 2, 3, 5 are stated as
expected to be provable at small β; items 7–10 are a numerical program whose rigorous control is
left open.

**What the paper identifies as the hard step.** "Showing that the gap is maintained at
arbitrarily small coupling and infinite volume, and that a continuum limit can be reached, is a
more difficult task which involves renormalization". And on iterated truncation: "Multiple
iterations may be challenging and entanglement considerations may play an important role"; the
regime of larger β and larger volumes "is a challenging regime where the conjunction of numerical
and rigorous methods could be used". No mechanism for a per-step error bound is given.

**Models and dimensions.** O(2) and O(3) nonlinear sigma models (2D; O(3) is the test case),
U(1) and SU(2) (more generally SU(N)) Wilson gauge theory in 3 and 4 Euclidean dimensions. Z2 is
not discussed. 4D SU(2) and U(1) appear only through earlier Fisher-zero and density-of-states
numerics (zeros of 4D SU(2) "appear to stabilize at a distance greater than 0.15 from the real
axis").

**References it leans on (from the fetched reference list).**

- The problem and the 2026 context: Jaffe–Witten [1]; OpenAI's Lean submission of 28 Oct 2026
  [18] and the Yang–Mills group assessment of 10 Nov 2026 by Douglas, Jaffe, Nissim and
  Rajasekaran [19], quoted as: "the submission proves that a relativistic QFT satisfying the
  Wightman axioms can be constructed as a scaling limit of four-dimensional Wilson lattice gauge
  theory for any simple compact gauge group. It does not prove that the infinite-volume limit is
  unique, nor that there is a mass gap"; Balaban [20, 21]; Douglas, Nature Rev. Phys. 8, 86
  (2026) [22], quoted as "Conceivably, the Tensor Renormalization Group will be adequate";
  Douglas–Hoback–Mei–Nissim, arXiv:2603.15770 [52].
- TRG: Levin–Nave, Xie et al. (HOTRG), Evenbly–Vidal, Yang–Gu–Wen [23–27]; Liu et al.,
  arXiv:1307.6543 [28]; Meurice–Sakai–Unmuth-Yockey, Rev. Mod. Phys. 94, 025005,
  arXiv:2010.06539 [35]; recent 3D/4D gauge TRG numerics [40–45].
- Tomboulis's decimation picture [39, 67–70], Ito–Seiler's objection [71], and its
  complexification by Denbleyker et al., arXiv:1005.1993 [72]; Fisher zeros [73–75].
- 2D O(N): OpenAI, "Exponential decay in two-dimensional classical O(n) models" with Lean
  formalization [59]; Ding–Huang–Yang, arXiv:2611.04908 [61]; Pei, arXiv:2611.01532 [62].
- SDP two-sided bounds for lattice gauge theory: Vallée et al., arXiv:2610.06272 [76].

**Notable omission (checked against the reference list).** The paper does not cite the rigorous
tensor-RG literature of Kennedy, Rychkov and Ebel (Section B). The only tool in existence for
proving per-step TRG error bounds is therefore absent from the roadmap.

**Verified how.** `https://arxiv.org/abs/2612.06189` (abstract page) and
`https://arxiv.org/pdf/2612.06189` (full text read via `pdftotext`, all 7 pages).

---

## B. Rigorous tensor RG

### B1. Kennedy and Rychkov, high-temperature fixed point (arXiv:2107.11464)

**Bibliographic data (FETCHED).** Tom Kennedy, Slava Rychkov, "Tensor RG approach to
high-temperature fixed point", J. Statist. Phys. 187 (2022) 33; arXiv v3, 8 Jan 2023.

**Setting.** Four-leg real tensors on `V = ℓ²(Z_{≥0})` with the Hilbert–Schmidt (Frobenius) norm
`‖A‖ = (Σ A_{ijkl}²)^{1/2}`. No truncation: "Our RG maps will preserve the partition function
exactly." The enlarged leg space is mapped back by a fixed isometric isomorphism
`J : V → V ⊗ V`. The fixed point `A_*` has the single nonzero entry `(A_*)_{0000} = 1`. The key
norm fact is `‖C‖ ≤ ‖A‖ ‖B‖` for any contraction `C` of `A` with `B`.

**RG map.** Three stages: type 0, a gauge transformation (bounded invertible `G_h`, `G_v` on
horizontal and vertical bonds, Prop. 2.1) removing the first-order one-leg components; type I,
the plain contraction of four copies (Prop. 2.2), which is not contractive because of
corner-double-line (CDL) tensors with linearized eigenvalue 1; type II, a contraction with a
disentangler `R` (Prop. 2.3) that removes the "dangerous diagram". Each stage ends by
normalizing with `N = A_{0000}`.

**Theorem 2.1 (verbatim).** "Let A = A∗ + δA be a normalized tensor (A0000 = 1). It is possible
to perform a tensor RG transformation followed by normalization which maps A to a normalized
tensor A′ = A∗ + δA′ with ‖δA′‖ ⩽ C‖δA‖^{3/2}." The constant is not computed: "The constant
C = O(1) could be extracted by following carefully the proofs of the propositions; we will not
do it here."

**What "error bound" means here.** There is no truncation error. The bound controls the distance
to the fixed point of an exact map; it is a stability statement, not an approximation statement.

**Stated open problem (verbatim).** "We are therefore optimistic that in the not too distant
future the existence of a nontrivial tensor RG fixed point for the 2D Ising and other 2D lattice
models will be proved. … First, using an appropriate tensor RG transformation, one constructs
numerically an approximate RG fixed point. Then, by functional analysis, one proves that an
exact fixed point exists nearby. This would therefore be a computer-assisted proof, in the
spirit of Lanford's construction of the Feigenbaum fixed point. We think this is a very
interesting open problem."

**Verified how.** `https://arxiv.org/abs/2107.11464`, `https://arxiv.org/pdf/2107.11464`
(Sec. 2 and Sec. 3 read).

### B2. Kennedy and Rychkov, low temperatures (arXiv:2210.06669)

**Bibliographic data (FETCHED).** "Tensor Renormalization Group at Low Temperatures:
Discontinuity Fixed Point", Ann. Henri Poincaré (arXiv v3 is the published version; cited
elsewhere as AHP 25 (2024) 773–841).

**Statements.**

- Theorem 4.1 (restating B1 with analyticity): for small ε there is a tensor RG map
  `τ_ε = (U_ε, ν, R)` "with lattice rescaling factor b = 4, preserving the partition function",
  with ν and R analytic, `ν(B) = 1 + O(‖B‖²)`, and `‖R(B)‖ ⩽ C ε^{1/2} ‖B‖`.
- Theorem 6.1: on tensors `α A^{(+)} + (1−α) A^{(−)} + B` with `‖B‖ < ε` (HS norm; complex α in
  a strip of half-width `w < 0.049`), an analytic RG map with `b = 4`,
  `ν = α^{16} + (1−α)^{16} + O(B²)`, `α′ = r(α) + O(B²)`, `B′ = ε^{1/2} O(B)`.
- Section 7 consequences: two stable fixed points and one unstable discontinuity fixed point; a
  critical field `h_c`; analyticity of the free energy for `h ≠ h_c`; discontinuity of the
  magnetization at `h_c`. A new proof of known first-order-transition results.

**Stated open problems (Sec. 8).** Correlation functions at high and low T; `n ≥ 3` coexisting
phases; other 2D lattices and `d ≥ 3`; disordered Ising; continuous-spin models, where the 2D
O(N) model is written explicitly as a tensor network with
`A(n_1, …, n_4) = exp β(n_1·n_2 + n_2·n_3 + n_3·n_4 + n_4·n_1)`. From the introduction: "The
critical fixed point remains however a challenge … Constructing such a fixed point rigorously
probably requires a computer-assisted approach. For hierarchical models this was accomplished
long ago, but for physically interesting lattice models with translationally invariant
interactions, such as e.g. the 3D Ising model, this is wide open."

**Verified how.** `https://arxiv.org/abs/2210.06669`, `https://arxiv.org/pdf/2210.06669`
(Secs. 1, 4, 6, 8 read; Sec. 7 by theorem headers only).

### B3. Ebel, 3D high temperature (arXiv:2401.04229)

**Bibliographic data (FETCHED, abstract only).** Nikolay Ebel, "3D Tensor Renormalisation Group
at High Temperatures", Ann. Henri Poincaré (cited elsewhere as AHP 26 (2025) 1291–1351).
Abstract: an RG map on tensors with infinite-dimensional legs, no truncation, which "contracts
the region around the tensor A∗" of the 3D high-temperature phase, giving convergence in
Hilbert–Schmidt norm. B5 describes it as using "rearrange disentanglers" and as "the only
current rigorous result" in 3D.

**Verified how.** `https://arxiv.org/abs/2401.04229` (abstract); PDF downloaded but not read.

### B4. Ebel, Kennedy and Rychkov, numerical fixed points (arXiv:2408.10312, 2409.13012)

**Bibliographic data (FETCHED).** "Rotations, Negative Eigenvalues, and Newton Method in Tensor
Network Renormalization Group", Phys. Rev. X 15, 031047 (2025). "Transfer Matrix and Lattice
Dilatation Operator for High-Quality Fixed Points in Tensor Network Renormalization Group",
Phys. Rev. B 112, 104424 (2025).

**Status: numerical, not rigorous.** "Much of our work here will be numerical and at an
intuitive level of rigor". Results: composing the RG map with a 90° rotation flips the sign of
the two marginal eigenvalues attached to linear changes of frame, which isolates the fixed
point; Newton's method on Gilt-TNR at `χ = 30` gives 2D Ising and 3-state Potts fixed-point
tensors to `10^{-9}` in Hilbert–Schmidt distance. The companion extracts scaling dimensions by
transfer matrix and lattice dilatation operator, with agreement "excellent up to the scaling
dimension 4.125".

**What they say is open (verbatim).**

- "In the future one may be able to prove that an exact fixed point tensor exists in a small
  neighborhood of numerical approximations, but this is beyond the scope of this work."
- The decay of sorted tensor elements sits just below the `I^{-1/2}` line that bounds finite
  Hilbert–Schmidt norm: "It may be that the Gilt-TNR algorithm does not have a fixed point with
  a finite Hilbert-Schmidt norm in the χ → ∞ limit. If so, the search for a rigorous
  infinite-dimensional fixed point will need to employ a different tensor network RG map."
- "the tensor RG fixed point equation has to be reformulated as a fixed point equation for a map
  which is a contraction in a neighborhood in an appropriate Banach space of
  infinite-dimensional tensors."
- From 2409.13012: "The rigorous theory of A∗ is not yet available. In particular, a tensor RG
  map capable of solving the CDL problem in the infinite bond dimension setting has not been
  defined."
- Footnote 6 of 2408.10312 disputes the "exact fixed-point tensor" claims of Ueda–Yamazaki
  (arXiv:2307.02523), Ueda (arXiv:2401.18068) and Cheng et al. (arXiv:2311.18005): "it has not
  been verified that the proposed exact fixed point tensors remain Hilbert-Schmidt when the
  cutoff is removed", and announces an argument that "tensor RG without disentangling cannot
  have an exact RG fixed point which is Hilbert-Schmidt and corresponds to a nontrivial CFT".
  That paper ("Renormalization Group with Tensor Networks: Exact Fixed Points, Hilbert-Schmidt
  Condition, and Necessity of Disentangling") is cited as "to appear"; a web search did not find
  an arXiv listing for it.

**Verified how.** `https://arxiv.org/abs/2408.10312`, `https://arxiv.org/pdf/2408.10312`,
`https://arxiv.org/abs/2409.13012`, `https://arxiv.org/pdf/2409.13012` (targeted passages).

### B5. Ebel, Kennedy and Rychkov, computer assistance (arXiv:2506.03247)

**Bibliographic data (FETCHED).** "Tensor Renormalization Group Meets Computer Assistance",
arXiv v2 of 22 Jun 2026; cited in arXiv:2612.09847 as Commun. Math. Phys. 408 (2027) 14. Julia
code in a public notebook (`HT.ipynb`); the master function is "about 300 lines".

**Method.** A new "2x1 map": coarse-grain by 2 in one direction, then rotate by 90°. It is
"truncation-free and does not rely on singular value decomposition", which matters because "SVD
would make it hard to obtain estimates for the tensor elements of the intermediate tensors and
to establish analyticity of the map." The tensor is split into `N = 63` orthogonal sectors; a
finite-dimensional "hat-tensor" bounds the HS norm of each sector; a monotone, subhomogeneous
"master function" `M` propagates the bounding box. Once `p̂^{(i_0+1)} ≤ λ p̂^{(i_0)}` with
`λ < 1` is verified by machine, the box shrinks forever (Key Lemma 2.4). "Using interval
arithmetic, such computer-assisted results are fully rigorous."

**Theorem 3.1 (verbatim).** "Fix the reweighting parameters wx = 2.2, wo = 2. Then Oδ,
δ = 0.02, is a basin of stability", where
`O_δ = {b : ‖b_{abcd}‖ ≤ δ for all abcd ≠ oooo}`. The machine check holds at `i_0 = 15` with
`λ = 0.96`. The total HS deviation can be as large as `0.02 √63 ≈ 0.16`.

**Model corollaries.** Prop. 3.4: 2D Ising is in the high-T phase for `β ≤ 0.12` (against
`β_c ≈ 0.44`, "roughly one quarter of the full high-T phase"; the best published cluster
expansion bound they know is `β < 0.151`). Prop. 3.5: 2D XY for `β ≤ 0.18995`. Prop. 3.3:
analyticity of the free energy in the interior of `O_δ`.

**Stated program for the critical point (verbatim).** "Our long range goal is to use ideas from
this paper to prove the existence of a critical fixed point tensor for some tensor RG map and
control the map in a neighborhood of this fixed point. … We express the tensor in the form
A = A0 + bf + b where A0 and bf are finite dimensional tensors and b is infinite dimensional.
A0 is an approximation to the critical fixed point. … The tensor b is controlled by a hat
tensor. Our experience with existing numerical RG maps make us optimistic that one can get an
approximate fixed point A0 that is easily within 0.02 of the exact fixed point. … Most existing
tensor network RG maps are not suitable for this program, in particular most use SVD which is
not compatible with our HS norms. But we are hopeful that we can build a good RG map by
modifying our 2x1 map."

**Verified how.** `https://arxiv.org/abs/2506.03247`, `https://arxiv.org/pdf/2506.03247`
(Secs. 1, 3, 4 read).

### B6. Later work to end of 2026

- **Rizi and Rychkov, arXiv:2612.09847 (FETCHED).** "Analytical Tensor RG studies for Nonlinear
  Sigma Model in Two Dimensions: First Steps", 6 Dec 2026. Not rigorous. The 2D O(N) model as a
  four-leg tensor on the sphere; exact RG forces extra variables; a truncated "Rule R" map is
  exactly consistent for `N = 2` and argued to be approximately so for `N ≥ 3`. Result:
  `β_eff` decreases per RG step by `C (N − 2)` with `C = 7/60`, the right sign and
  `N − 2` dependence, but "our value of C is about twice that of Polyakov. It would be
  interesting to resolve this discrepancy." The introduction says of OpenAI's NLSM and YM
  constructions that "to our knowledge no human is claiming to understand them in detail yet",
  and states the goal: "We hope that it should be possible to carry out rigorous TRG analysis
  for the NLSM at weak coupling." Its list of rigorous TRG work is exactly B1, B2, B3, B5.
  Verified: `https://arxiv.org/abs/2612.09847`, PDF introduction and reference list.
- **Fushio et al., arXiv:2611.33807 (FETCHED, abstract).** "Controlling truncation errors in
  loop tensor network renormalization", 25 Nov 2026. Numerical: at finite χ the truncation
  injects a relevant dimerization seed that sets the spurious correlation length. "Controlling"
  means a calibrated counterterm, not a proved bound.
- **Osborne and Stottmeister, arXiv:2304.03224 (FETCHED, abstract).** A different framework
  (operator-algebraic renormalization): an explicit analytic description of the critical 2D
  Ising fixed point through spin correlation functions, with "explicit error bounds for the
  approximation of continuum correlation functions". This uses the exact free-fermion solution;
  it is not a fixed point of a tensor RG map on a Banach space of tensors.

### B7. Answer to the question "does a rigorous critical TRG fixed point exist?"

**No, as of 27 Dec 2026, as far as this search can establish.** Evidence: (i) EKR
arXiv:2506.03247 v2 (June 2026) calls it a "long range goal" and sketches the proof; (ii)
Rizi–Rychkov (6 Dec 2026) list as rigorous TRG only the high-T, low-T, 3D high-T, and
computer-assisted high-T papers, and cite "N. Ebel and S. Rychkov, work in progress"; (iii) a
web search and a Delphi index search for a computer-assisted critical TRG fixed point returned
nothing later. No rigorous bounds on critical exponents from tensor RG exist either; the
exponents in B4 are floating-point numerics compared against the exact CFT values. The absence
of a result is an inference from these searches, not a statement found in one source.

---

## C. Rigorous DMRG and a-posteriori certificates

### C1. Landau, Vazirani and Vidick (arXiv:1307.5143)

**Bibliographic data (FETCHED).** "A polynomial-time algorithm for the ground state of 1D gapped
local Hamiltonians", submitted 19 Jul 2013. The Nature Physics 2015 journal reference is
UNVERIFIED (memory); the arXiv page shows no journal reference.

**Setting.** `H = Σ_{i=1}^{n−1} H_i` on `n` qudits of dimension `d`, `0 ≤ H_i ≤ 1` on sites
`{i, i+1}`, unique ground state `|Γ⟩`, constant gap `ε = ε_1 − ε_0`.

**Theorem 1 (verbatim up to typography).** "There is an algorithm that runs in time
n^{c(d,ε)} poly(n/η), where c(d,ε) = 2^{O(log d/ε)}, and with probability at least
1 − 1/poly(n) returns a matrix product state representing a state |Ψ⟩ such that
|⟨Ψ|Γ⟩| ≥ 1 − η." (The extraction lost the exponent structure of `c`; in the source the
exponent of `log d/ε` carries a power of 3. Check the PDF before quoting the exponent.)

**Verified how.** `https://arxiv.org/abs/1307.5143`, `https://arxiv.org/pdf/1307.5143` (p. 1–2).

### C2. Arad, Landau, Vazirani and Vidick (arXiv:1602.08828)

**Bibliographic data (FETCHED).** "Rigorous RG algorithms and area laws for low energy
eigenstates in 1D", v2 of 20 Jun 2017, "To appear in Comm. Math. Phys".

**Assumptions.** Local terms positive semidefinite with norm at most 1.
(FF) frustration-free with unique ground state; (DG) ground space of dimension `r = poly(n)`
with gap `ε_1 − ε_0 ≥ γ`; (LD) no gap, but at most `r = poly(n)` eigenvectors in
`[ε_0, ε_0 + η]`.

**Theorems (verbatim up to typography).**

- Theorem 6.1 (DG): for `δ ≥ 1/poly(n)`, "with probability at least 1 − 1/n the set of MPS
  returned by LOW-SPACE(H, δ) is δ-viable for T. The running time of the algorithm is
  n^{Õ(γ^{−2})}."
- Theorem 6.2 (FF): for `δ = n^{−ω(1)}`, the lowest-energy returned vector satisfies
  `|⟨z|Γ⟩| ≥ 1 − δ`, and "the algorithm runs in time O(n^{1+o(1)} M(n)), where
  M(n) = O(n^{2.38}) denotes matrix multiplication time."
- Theorem 6.3 (LD): returns `r` orthonormal states of energy at most `ε_0 + η − μ + δ`, in time
  `2^{poly log(n)}`.
- Area laws: Theorems 4.9 (DG) and 4.11 (LD); bond dimension polynomial in `r` and `n` and
  exponential in `γ^{-1}` or `η^{-1}`.

**Limits.** The algorithm is randomized and must be told which assumption holds and (in
practice) the gap. It certifies nothing a posteriori: correctness is conditional on the gap
assumption, which is the very thing one wants to prove.

**Verified how.** `https://arxiv.org/abs/1602.08828`, `https://arxiv.org/pdf/1602.08828`
(introduction and Sec. 6 theorem statements).

### C3. Roberts, Vidick and Motrunich (arXiv:1703.01994)

**Bibliographic data (FETCHED, abstract).** "Implementation of rigorous renormalization group
method for ground space and low-energy states of local Hamiltonians", Phys. Rev. B 96, 214203
(2017). A numerical implementation of the RRG procedure, non-variational, building the ground
space "in a tree-like manner"; "similar performance to DMRG in the case of a gapped
nondegenerate Hamiltonian" and better in some critical or highly degenerate cases. The
implementation uses heuristic parameter choices; it carries no proof for its outputs.

**Verified how.** `https://arxiv.org/abs/1703.01994` (abstract; PDF downloaded, not read).

### C4. Related algorithms (FETCHED, abstracts only)

- Huang, arXiv:1406.6355: a deterministic polynomial-time algorithm for general 1D gapped
  Hamiltonians, running time `n^{O(1)}` for precision `η = n^{−O(1)}`.
- Chubb and Flammia, arXiv:1502.06967 (Chicago J. Theor. Comput. Sci. 2016): degenerate gapped
  ground space in polynomial time, runtime exponential in the degeneracy.
- Long-range interactions: the Delphi index lists as open (INDEX, Physics Commons PC-003766) a
  polynomial-time algorithm for gapped 1D ground states with `1/r^α`, `α > 2`, interactions,
  with an unreviewed quasipolynomial claim; and (INDEX, PC-007731) an a-priori error bound for
  imaginary-time DMRG with truncation, posed in arXiv:2509.12014 and still open.

### C5. Hardness and failure of DMRG

- **Eisert, arXiv:quant-ph/0609051 (FETCHED, abstract).** Phys. Rev. Lett. 97, 260501 (2006).
  Globally optimizing over several sites of an MPS at once is, in the worst case, NP-hard,
  "hard even in approximation". States that for DMRG "both a proof of convergence to the
  globally best approximation and an assessment of its complexity are lacking".
- **Schuch, Cirac and Verstraete, arXiv:0802.3351 (FETCHED, abstract).** Phys. Rev. Lett. 100,
  250501 (2008). A class of 1D frustration-free Hamiltonians "with unique MPS ground states and
  a polynomial gap above, for which finding the ground state is at least as hard as factoring";
  dropping uniqueness gives an NP-complete class, so "it is not even possible to certify that
  the ground state has been found." Conclusion: proving convergence of variational MPS methods
  needs "more requirements than just MPS ground states and a polynomial spectral gap."
- **Xu et al., arXiv:2606.03836 (FETCHED, abstract).** "The bulk spectral gap is certifiable
  from above but uncomputable from below" (v5, 28 Oct 2026). A convergent hierarchy of certified
  upper bounds on the bulk gap; undecidability of the bulk gap already for translation-invariant
  nearest-neighbor chains of fixed local dimension, so "no general algorithm produces convergent
  lower bounds"; the bulk-gaplessness promise problem is RE-complete. Gap lower bounds must
  therefore use model-specific structure.
- I did not find, in two web searches and one Delphi search, a 2024–2026 theorem proving
  convergence of standard two-site DMRG under a constant-gap assumption, nor a new explicit
  "DMRG gets stuck" family beyond the 2006–2008 results. Absence of a search hit is weak
  evidence.

### C6. Lower bounds on the ground energy (the certificate side)

- **Kull, Schuch, Dive and Navascués, arXiv:2212.03014 (FETCHED).** Phys. Rev. X 14, 021008
  (2024). The energy density of a translation-invariant chain is bounded below by
  `E_LTI(n)`, the minimum of `Tr h ρ^{(2)}` over locally translation-invariant `n`-site states;
  `E_LTI(n)` is non-decreasing in `n` but costs exponentially in `n`. Coarse-graining maps taken
  from an MPS or tree tensor network compress the constraints, giving a relaxation with
  `E_relax(n, D) ≤ E_LTI(n) ≤ E_TI`. Reported effective sizes: `n_eff ≃ 120` for critical TFI at
  `D = 6`, `≃ 60` for the spin-½ Heisenberg chain at `D = 7`; the lower-bound error is
  "generally comparable to the upper bounds obtained from the variationally optimized MPS".
  Models include the spin-1 Heisenberg chain. No gap or frustration-freeness is assumed; the
  output is a bound on energy density in the thermodynamic limit, not on the gap.
  *Rigor caveat (from the source).* Certification takes the solver's dual variables, checks
  the dual constraints "by exact diagonalization of the matrices involved", and shifts by the
  minimal eigenvalues to restore feasibility. The paper does not state that these eigenvalues
  are enclosed in interval arithmetic, so the bounds are rigorous modulo floating-point
  eigenvalue error. Verified: `https://arxiv.org/pdf/2212.03014` (abstract, Sec. II, Sec. IV C).
- **Baumgratz and Plenio, arXiv:1106.5275 (FETCHED, abstract).** New J. Phys. 14, 023027 (2012).
  Lower bounds from an SDP that replaces positivity of the density matrix by positivity of
  moment matrices; polynomial in system size; Ising and Heisenberg tests. Solver output is
  floating point.
- **Naceur, Wang, Magron and Acín, arXiv:2512.17713 (FETCHED, abstract).** "Certified bounds on
  optimization problems in quantum theory": solver bounds "can - and often do - exceed the
  global optimum"; rational post-processing turns inexact SDP data into certified bounds.
- **Vallée et al., arXiv:2610.06272 (FETCHED, abstract).** SDP hierarchy for lattice gauge
  theory: certified energy intervals with relative spread 0.04% for a (1+1)D Z2 theory with
  fermions on 129 sites and 2.08% for (2+1)D pure Z2 on 97 sites, plus bounds on Wilson loops.
  Whether "certified" includes rounding control was not checked.
- **Ono, Zhang and Po, arXiv:2603.17856 (FETCHED, abstract).** Bootstrap bounds (second-order
  cone and SDP) on tensor-network contractions, giving "certified lower and upper bounds on
  expectation values"; proof of principle for translation-invariant MPS.
- **Anderson bound, Temple and Weinstein inequalities, Kato–Temple.** UNVERIFIED (memory).
  Anderson: `E_0(H)` is at least the sum of ground energies of the pieces of any decomposition
  `H = Σ H_k`. Weinstein: some eigenvalue lies within `σ` of `⟨H⟩` (σ² the variance). Temple:
  `E_0 ≥ ⟨H⟩ − σ²/(E_1^{lb} − ⟨H⟩)` given a lower bound `E_1^{lb} > ⟨H⟩` on the first excited
  energy. A web search returned Hubig–Haegeman–Schollwöck (arXiv:1711.01104), which uses the
  variance for extrapolation, a heuristic; it returned no paper that makes the MPS variance and
  the required `E_1` lower bound both rigorous. I did not identify the "Kliesch et al." paper
  named in the task and report nothing about it.

### C7. Lower bounds on the gap

- **Rozmán, Molnár and Schuch, arXiv:2607.19078 (FETCHED, abstract).** Quantum 10, 2299 (2026).
  Improves the Fannes–Nachtergaele–Werner method for parent Hamiltonians of MPS by computing the
  overlap of local ground spaces "exactly and efficiently". Frustration-free only.
- **Rao, arXiv:2510.08427 (FETCHED, abstract).** A convergent SDP hierarchy certifying lower
  bounds on the gap of a qubit Hamiltonian "without assuming frustration-freeness or geometric
  locality", by bounding `λ_0 + λ_1` on the exterior square and combining with an upper bound on
  `λ_0`. Finite `n`; convergence at level `n`.
- **Scheer and Khalaf, arXiv:2610.18854 (FETCHED, abstract).** Laughlin gap greater than
  `1/100` in the thermodynamic limit via Knabe's criterion `H² ⪰ ε H`, a finite SDP, and "exact
  interior feasible points for large rational SDPs". Frustration-free.
- **Nancarrow and Xin, arXiv:2211.03819 (FETCHED, abstract).** Bootstrap bounds on the gap and
  matrix elements of the infinite transverse-field Ising chain from equations of motion.
- **Purity bootstrap (the method of this repository).** See D3. It is the only method in this
  list that proves a volume-uniform gap for non-frustration-free, non-integrable chains, and its
  inputs are finite-ring partition-function enclosures rather than variational states.

### C8. Answer to "best existing a-posteriori certificates for MPS"

For the *energy*: an MPS gives a rigorous upper bound only if its contraction is done in exact or
interval arithmetic (done in this repository's spin-1 route and in the OpenAI Haldane proof; not
standard practice). The best lower bounds matched to MPS are the Kull et al. relaxations, with
accuracy comparable to the variational error, rigorous up to floating-point eigenvalue checks;
rational post-processing (Naceur et al.; Scheer–Khalaf) removes that caveat in other settings.
For the *gap*: no certificate takes a DMRG state of a generic gapped non-frustration-free chain
and returns a proved thermodynamic-limit gap. What exists is FNW/Knabe-type bounds
(frustration-free), finite-size SDP hierarchies, and the purity bootstrap (reflection-positive
models, finite thermal input).

---

## D. Adjacent rigorous computation, formalization, and AI-generated gap proofs

### D1. Computer-assisted RG fixed points

- **Lanford, Feigenbaum fixed point.** Bull. AMS 1982. UNVERIFIED (memory) as to bibliographic
  detail; verified only that Kennedy–Rychkov cite "O. E. Lanford, A computer-assisted proof of
  the Feigenbaum conjectures, Bull. …" as the template for their program.
- **Koch and Wittwer, hierarchical models.** UNVERIFIED (memory): computer-assisted
  construction of a nontrivial fixed point for a 3D hierarchical (Dyson-type) model, CMP
  1986–1994. Verified only indirectly: Kennedy–Rychkov state "For hierarchical models this was
  accomplished long ago".
- **Giuliani, Mastropietro and Rychkov, arXiv:2008.04361 (FETCHED, abstract).** JHEP 2021, 26.
  A nonperturbative, fully rigorous fixed point for symplectic fermions with a long-range
  kinetic term and quartic interaction: "We identify the Banach space of interactions, which
  the fixed point belongs to, and we determine it via a convergent approximation scheme." The
  space contains all irrelevant terms with kernels decaying as a stretched exponential; the
  fixed point is analytic in ε. Small parameter ε; not computer-assisted.
- **Gawędzki–Kupiainen and Balaban.** Cited by Rizi–Rychkov and Meurice as the rigorous RG
  underlying the OpenAI constructions. Not fetched.

### D2. Formalizations

- **Douglas, Hoback, Mei and Nissim, arXiv:2603.15770 (FETCHED, abstract).** "Formalization of
  QFT": the free bosonic field in 4D Euclidean spacetime satisfies the Glimm–Jaffe/OS axioms, in
  Lean 4; the three initial assumptions (Minlos, nuclearity of Schwartz space, Goursat) have
  since been removed.
- **OpenAI Yang–Mills construction, Lean submission of 28 Oct 2026.** See E1.
- **Ohta, arXiv:2612.40437 (FETCHED, abstract).** Lean 4 analysis of the public Yang–Mills
  specification; see E.
- **This repository.** Lean 4 doubling chain for the spin-1 Heisenberg chain and seven further
  models; one record (Ising chain at `g = 1/4`, `h = 1/20`) is proved entirely inside Lean, seed
  included. Source: this repository's `AGENTS.md` and `code/lean/`; not re-run in this session.
- **No formalization of any tensor-RG theorem was found** (no Lean, Coq, or Isabelle
  development of B1, B2, B3 or B5). The EKR code is a Julia notebook with interval arithmetic.

### D3. AI-generated proofs on spectral gaps

- **OpenAI, "The periodic spin-one Haldane gap"** (dated 24 Sep 2026, public 6 Oct 2026) and
  "A boundary-field gap for the spin-one Heisenberg chain" (`h = 3/5`, gap above
  `log(10)/392`). INDEX for the release records; the numbers agree with this repository's paper.
  The original PDFs were not opened in this session.
- **Lu, arXiv:2611.11049 (INDEX plus repository).** `Δ_L > 0.0729` for even `L ≥ 36` from the
  same finite data, against OpenAI's `(log 20)/784` for even `L ≥ 2304`.
- **Grover, arXiv:2611.07400 (FETCHED, abstract).** Extends the purity bootstrap to arbitrary
  dimension, to bounds on the splitting of nearly degenerate states plus a gap above them (2+1D
  toric code in a field, 2+1D transverse-field Ising), to fermions, and to PEPS correlation
  decay (Jian–Zaletel state). Declares use of GPT-6 Astra (INDEX).
- **Tasaki, arXiv:2610.34330 (FETCHED, abstract).** Uniqueness of the translation-invariant
  ground state of the infinite spin-1 chain and of the J–D model for small `|D|`, using OpenAI's
  analytic machinery and numerical inputs; does not cover non-translation-invariant states.
- **Richards-Smith, arXiv:2611.39275 (FETCHED, abstract).** Gap above `log(20)/368` for even
  `L ≥ 896` when `|D/J − 1/4| ≤ 10^{-7}`; Lean 4 checks the deduction from 88 thermal-trace
  enclosures and a 112-site variational bound "which are certified separately".
- **Spin 2 (INDEX only).** Yuan, GitHub repository claiming a gap above `J/6200` on even rings
  `n ≥ 4` with Lean; a Physics Commons entry lists a second claim above `J/120000`. Status per
  the index: community results, AI-checked, not independently refereed.
- **Kmecl (INDEX only).** Two-leg spin-½ Heisenberg ladder, `γ > 0.1435` for even `L ≥ 32`,
  Lean 4 via CertifiedGaps.
- **4D lattice gauge variants of the purity criterion (INDEX only, Zenodo, unrefereed).**
  Maloney, "A one-box purity criterion, with threshold 1/48, for the transfer-matrix gap of
  four-dimensional SU(3) lattice gauge theory"; Rayn-McLean, "Measuring and mapping the 4D
  lattice SU(2) mass-gap criterion: box-doubling data, a weak-coupling audit, and routes that
  fail" (the summary says it "does not solve" the problem).

---

## E. The 2026 Yang–Mills landscape

### E1. The OpenAI construction and its assessment

- 26 Oct 2026: OpenAI announcement (INDEX; summary: Lean formalization of Yang–Mills existence
  completed 16 Oct; "makes no mass-gap claim").
- Shepherding committee (Douglas, Gross (chair), Jaffe, Klebanov, Nekrasov): four statements,
  27 Oct to 25 Nov 2026. **4th statement FETCHED**
  (`https://www.kitp.ucsb.edu/sites/default/files/4th-Statement-About-Quantum-YangMills-Theory_Nov-25.pdf`):
  "The formal theorem OpenAI offered as the test of its claim was initially a bit too weak to
  establish that the theory constructed is Yang–Mills theory, and we had to formulate stronger
  tests of our own, which the submission passed. In addition, the earlier work on which the
  construction rests is not properly credited." Remaining OpenAI material was released on
  25 Nov "as we received it … not an endorsement", at `github.com/yang-mills-group`.
- Assessment of 10 Nov 2026 (as quoted by Meurice, FETCHED there; the report itself was not
  opened): the submission constructs a Wightman QFT as a scaling limit of 4D Wilson lattice
  gauge theory for any simple compact group; "It does not prove that the infinite-volume limit
  is unique, nor that there is a mass gap".
- **Status: existence accepted by the working group; mass gap open.**

### E2. 2026 arXiv papers (all FETCHED at the abstract level)

| arXiv | Authors | What it claims | Status by its own abstract |
|---|---|---|---|
| 2612.06189 | Meurice | TRG roadmap (Section A) | Program; no theorem |
| 2612.09847 | Rizi, Rychkov | Analytic TRG for 2D NLSM, `C = 7/60` | Not rigorous; factor 2 from Polyakov |
| 2612.40437 | Ohta | Lean analysis of the finite-mass clause of the public YM specification; a boundary-value uniqueness property holds for one insertion and fails for two or more | Lean-verified; about the statement, not the gap |
| 2612.30552 | Shabir, Gunara, Faizal | Conditional mass-gap theorem (536 pages) | "Establishing the uniform Wilson estimates and constructing and identifying the renormalized local fields remain open." |
| 2612.28122 | Suzuki | Review of monopole (VNABI) explanation of the gap | Lattice-numerical, not a proof |
| 2612.00046 | Dybalski, Tanimoto, Stottmeister | Non-technical discussion of what would count as a solution; Balaban approach | Discussion |
| 2611.39042 | Shen | Anisotropic lattice YM: mass gap in 3D for any `β_12` with small `β_13`, `β_23`; extension to higher dimensions; uniqueness of the Gibbs measure | Theorem (math.PR), lattice, no continuum limit |
| 2611.11534 | Mihajlovic | SU(2) spectral bounds and continuum criteria (414 pages) | "A nontrivial four-dimensional spatial-cutoff construction and a positive spectral bound along it are not established" |
| 2608.10133 | Nair | Outline for the 3D YM gap via a Laplacian eigenvalue inequality on configuration space | "outlines of a proof" |
| 2606.19362 | Faizal, Shabir | Full 4D SU(N) construction with mass gap and confinement (Fortsch. Phys. 74, e70097) | Claims a complete solution; I found no independent verification, and the same group's December paper (2612.30552) states only a conditional theorem |
| 2611.04908 | Ding, Huang, Yang | Exponential decay for 2D O(N), `N ≥ 3` (and real `N > 2`), every temperature | Theorem (math.PR); human proof of Polyakov's prediction |
| 2611.01532 | Pei | Stability of the massive 2D Heisenberg phase under small anisotropy | Theorem, partly conditional on another manuscript |
| 2603.15770 | Douglas et al. | Lean formalization of the free field OS axioms | Complete |

### E3. Non-arXiv claims (INDEX only; none refereed, none checked here)

- Hexagon 2610.00341, Bhattacharjee et al., "One Cube Estimate Implies the Yang–Mills Mass
  Gap": strong-coupling gap plus a reduction of the general gap to one averaged estimate in a
  single cube. AI-generated, declared. Conditional.
- Hexagon 2611.00543, Zeng, "From Four-Dimensional Wilson Lattice Gauge Theory to Quantum
  Yang–Mills Theory, with a Conditional Mass-Gap Theorem": a write-up of the Lean-verified
  construction. Conditional.
- Hexagon 2612.05550, 2612.05551, 2612.05555: "certified" spectral ordering and mass gaps for
  two- and three-matrix bosonic SU(2)/SU(3) Yang–Mills quantum mechanics (a finite number of
  degrees of freedom, not field theory).
- Zenodo: "TERMINUS: The Yang–Mills Proof Programme" (Morales Gonzalez); "From Wilson Blocks
  to a Yang–Mills Mass Gap" (June 2026); "Spatial Separator Methods for Thermal Trace Bounds
  and the Mass Gap Problem in Four-Dimensional SU(2)"; a long series on open SU(3) Wilson
  lattices; "The exact threshold of the total-variation Dobrushin criterion for SU(2) lattice
  Yang-Mills theory in dimensions three and higher"; the purity-criterion notes in D3.
- Palomar/GitHub: "Yang-Mills mass gap: a reduction of the transfer gap to collar decay";
  `consensusframework/yang-mills-mass-gap`; `mrdouglasny/lgt` (Lean lattice gauge theory).
- The committee's 4th statement says it has "received several submissions" on 4D Yang–Mills
  beyond OpenAI's and will review as time permits.

**Summary of status.** Existence: one Lean-checked construction accepted by an expert group,
with attribution and statement-strength caveats. Mass gap: no accepted proof; every serious 2026
claim is conditional, restricted to strong or anisotropic coupling, or unreviewed.

---

## Gaps in the literature = openings

Each item names something unproved that a finite certified computation plus a Lean argument
could plausibly settle. Feasibility remarks are my inference.

1. **Formalize the EKR high-temperature theorem.** Theorem 3.1 of arXiv:2506.03247 reduces to
   (a) monotonicity and subhomogeneity of an explicit master function on a 63-dimensional box,
   (b) Key Lemma 2.4, and (c) one interval-arithmetic check (`i_0 = 15`, `λ = 0.96`). No
   formalization exists. Part (c) is a small rational computation that could run in the Lean
   kernel; parts (a), (b) are order-theoretic. This would be the first machine-checked tensor-RG
   theorem.
2. **Extract the constant in Kennedy–Rychkov Theorem 2.1.** `C` in `‖δA′‖ ≤ C ‖δA‖^{3/2}` is
   never computed. An explicit `C` gives an explicit basin radius `1/C²`, comparable with EKR's
   `0.02`-per-sector box.
3. **Enlarge the certified high-T region.** EKR prove 2D Ising for `β ≤ 0.12`; cluster
   expansion gives `β < 0.151`; `β_c ≈ 0.4407`. The reweighting parameters were chosen by hand
   ("it would be interesting to optimize them systematically"). A certified search over
   `(w_x, w_o)`, finer sectors, or a few exact RG steps of the finite part before applying the
   box is a finite computation with a clear figure of merit.
4. **A-posteriori theorem for a truncated TRG step.** Every rigorous TRG result avoids
   truncation; every numerical TRG result truncates without a proved bound (Fushio et al.
   control it empirically). Openable statement: for HS tensors, replacing `A` by a truncation
   `A_χ` with `‖A − A_χ‖ ≤ η` changes the free energy per site of an `ℓ × ℓ` network by at most
   an explicit function of `η` and of a certified lower bound on `|Z|`. The contraction
   inequality `‖C‖ ≤ ‖A‖ ‖B‖` gives the numerator; the missing ingredient is the lower bound on
   `Z`, which reflection positivity supplies in the models of this repository.
5. **Bridge TRG and the spacetime bootstrap.** The purities `P_s(n, β)` and `P_τ(n, β)` are
   ratios of partition functions of doubled networks, which is what one exact TRG step relates.
   A certified TRG evaluation of `log Z_n(β)` with interval error bars would replace full
   diagonalization as the seed source and reach larger `n_0`, which is the bottleneck for the
   open targets. This needs item 4.
6. **Rigorous Fisher-zero exclusion (Meurice's step 9) at finite volume.** For a
   reflection-positive transfer matrix, `Z(β) = Σ λ_j^{N_τ}`; a certified zero-free region of
   `Z_L(β)` in a complex neighborhood of a real interval follows from interval enclosures of
   `Z` and `Z′` (argument principle or a Rouché bound). A finite computation for 2D O(3) or
   for the spin chains here. Whether zero-freeness uniform in `L` implies a gap is the
   unproved link; a Lean statement of the precise implication (zeros at distance `≥ c` for all
   `L` and `N_τ` implies `λ_1/λ_0 ≤ 1 − c′`) would show what Meurice's criterion needs.
7. **Close the factor of 2 in Rizi–Rychkov.** `C = 7/60` against Polyakov's one-loop value is
   an explicit analytic discrepancy in a truncated map; identifying which discarded "extra
   variable" couplings restore the coefficient is a finite symbolic computation (they ship a
   Mathematica file).
8. **Interval-certified Kull et al. bounds.** Their dual certificates rest on floating-point
   minimal eigenvalues. Re-checking the dual feasibility with `VerifiedSpectra`-type enclosures
   (already in this repository) would yield the first fully rigorous thermodynamic-limit
   energy-density lower bounds for the spin-1 Heisenberg chain, to pair with exact-arithmetic
   MPS upper bounds.
9. **A certified Temple bound for MPS.** Needs an interval enclosure of `⟨H⟩` and `⟨H²⟩` for an
   MPS and a rigorous lower bound on `E_1`. The purity bootstrap now supplies a finite-size gap
   lower bound `Δ_L`, hence `E_1 ≥ E_0^{lb} + Δ_L`. Combining the two gives two-sided
   ground-energy enclosures at sizes far beyond exact diagonalization. No paper found does
   this.
10. **Strong-coupling lattice gauge gap with explicit constants.** Meurice's "obvious" limits
    and Shen's anisotropic theorem are qualitative. For Z2 or U(1) gauge theory in 2+1D on a
    cylinder, the transfer matrix is reflection positive and small boxes are enumerable; a
    certified purity-doubling seed (Grover's higher-dimensional criterion) would give an
    explicit `β` interval with a proved uniform gap. The unreviewed Zenodo notes of Maloney
    (threshold `1/48`) and Rayn-McLean attempt the 4D non-Abelian version and report routes
    that fail; an abelian low-dimensional case with exact arithmetic is the tractable first
    step.
11. **The critical TRG fixed point itself.** Open and explicitly targeted by EKR (decompose
    `A = A_0 + b_f + b`, control `b` by a hat-tensor, need an SVD-free map with a
    Hilbert–Schmidt fixed point). Not a small project, but two sub-lemmas are finite: (a) an
    interval-arithmetic Newton–Kantorovich certificate for the finite-dimensional part of a
    2x1-type map at fixed χ; (b) a certified test of whether sorted tensor elements decay
    faster than `I^{-1/2}` for a candidate map.
12. **Hardness-aware scoping.** Since bulk-gap lower bounds are uncomputable in general
    (arXiv:2606.03836) and MPS ground states can be NP-hard to find or certify
    (arXiv:0802.3351), any "DMRG output becomes a theorem" pipeline must name the structural
    hypothesis that makes it work (reflection positivity here; frustration-freeness for
    FNW/Knabe). A short Lean-stated meta-theorem collecting which hypotheses suffice would
    organize the field.
