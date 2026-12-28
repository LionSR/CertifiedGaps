# Numerical renormalization methods that prove theorems

Working directory of a new direction: turn DMRG and tensor RG from numerical methods into
methods whose output is a theorem. This file is the route memo and the status log. Everything
below is labeled as proved in Lean, certified by computer, floating-point evidence, or plan.

Surveys of the three libraries and of the literature are in
`supplementary/rigorous-rg/survey/` (`certifiedgaps.md`, `tnlean.md`, `lgtlean.md`,
`literature.md`).

## The Lean results at a glance

The Lean library is `CertifiedGroundStates` (named `RigorousRG` until 2026-12-28; the reviews, and the
comments of three hash-pinned scripts, keep the old name). It certifies variational states; it contains
no theorem about a renormalization-group map or fixed point. This directory keeps its name because it
also records the tensor-RG attempts (Route 2).

**Start with [`code/lean/CertifiedGroundStates/MainResults.lean`](../lean/CertifiedGroundStates/MainResults.lean).** It states every main
theorem with one definition, `IsGroundStateUpTo`, and one list of assumptions, `SpinOneInputs`.
Build it with `lake build CertifiedGroundStates.MainResults`; the build fails if a main theorem uses `sorry`,
`native_decide`, or an extra axiom.

The idea in one line: a proved gap `Δ` turns the energy `E` and variance `σ²` of a variational
state into error bars, `E − σ²/(Δ − t) ≤ E₀ ≤ E`, where `t < Δ` is a coarse bound on `E − E₀`.

| theorem | what it says | assumes |
|---|---|---|
| `energy_and_weight_of_gap` | the error bars, and weight outside the ground state `≤ σ²/(Δ(Δ − t))`, for any Hermitian matrix | gap, coarse bound |
| `ising_64`, `ising_1024`, `ising_65536` | eight explicit integers give the Ising ground state up to weight `9.0e-7`, `1.5e-5`, `9.2e-4` | **nothing** |
| `spinOne_56`, `spinOne_1024` | spin-1 Heisenberg ring: `E₀` within `1.1e-5`, weight `≤ 6.9e-5` | `SpinOneInputs` |
| `spinOne_energy_density` | `−1.4014840488 ≤ E₀(L)/L ≤ −1.4014840336`, every even `L ≥ 1024` | `SpinOneInputs` |
| `spinOne_string_order` | 1024 spins: string order `≥ 0.357`, spin correlation `≤ 0.017` in modulus, at distance 512 | `SpinOneInputs` |
| `spinOne_biquadratic` | `⟨(S·S)²⟩` per bond `≤ 2.3716`, every even `L ≥ 128`; upper bound only | `SpinOneInputs` |

`SpinOneInputs` is a list of inequalities certified by computer outside Lean: two purities at 56
sites, one energy bound at 16 sites, and energies, variances and correlations of trial vectors.
None mentions the ground state of a long ring. If one of them were wrong, the spin-1 theorems
would say nothing; the Ising theorems do not have this caveat.

Reading order after that: `Certificate.lean` (the inequality), `EnergyMonotone.lean` (the coarse
bound for long rings), `RingMPSVariance.lean` (`⟨H²⟩` of a matrix-product state),
`RingSubadditive.lean` (energy density), `SpinOneBiquadratic.lean` (bond average).

## Where the literature stands (checked 2026-12-27, see `literature.md`)

- Rigorous tensor RG exists only near trivial fixed points: high temperature (Kennedy–Rychkov
  2107.11464; computer-assisted, Ebel–Kennedy–Rychkov 2506.03247, 2D Ising for `β ≤ 0.12`), low
  temperature (2210.06669), 3D high temperature (Ebel 2401.04229). No rigorous critical fixed
  point, no rigorous exponent. All of these avoid truncation; all numerical TRG truncates
  without a proved bound.
- Rigorous DMRG: the algorithms of Landau–Vazirani–Vidick and Arad–Landau–Vazirani–Vidick are
  formalized in TNLean, but they are a priori algorithms conditional on a gap. The survey found
  no pipeline that turns a variational state of a generic (non-frustration-free) chain into a
  theorem about the true ground state; that search was not exhaustive.
- Meurice's roadmap (2612.06189) has no theorem and names no mechanism for its hard step.

## Route 1 (active): a certified gap makes a variational state a theorem

**The inequality is Temple's.** For a state `ψ` with energy `E` and variance `σ²`, and a spectrum
`{E₀} ∪ [E₀ + Δ, ∞)`, the excess `x = E − E₀` satisfies `x (Δ − x) ≤ σ²` (Temple, Kato). The
quadratic has two branches; an a priori bound `ℓ ≤ E₀` with `E − ℓ ≤ t < Δ` selects the lower one:

    E − σ²/(Δ − t) ≤ E₀ ≤ E,        1 − |⟨ψ₀|ψ⟩|² ≤ σ²/(Δ (Δ − t)).

What is assembled here is the supply of the three inputs for a chain that is not frustration
free, at lengths far beyond exact diagonalization:

| input | source | status |
|---|---|---|
| gap `Δ`, uniform in the ring length | spacetime bootstrap of this repository | Lean, from a computer-certified seed |
| branch selection `ℓ` | `E₀(q)/q ≥ E₀(p)/p` for even `p ≤ q` on a reflection-positive ring (Lean), and a Collatz–Wielandt bound on a small ring (exact integers) | Lean + certified computation |
| `E`, `σ²` of a matrix-product state | exact integer contraction of `⟨ψ|ψ⟩`, `⟨H⟩`, `⟨H²⟩` | certified computation |

The purities of the bootstrap are scale free and carry no absolute energy, so the branch
selection has to come from elsewhere; the required accuracy is `E − ℓ < Δ` in total energy, not
per site. The survey (`literature.md`, C) found Temple-type bounds and the lower bounds of Kull
et al. for matrix-product states, but no instance where a certified gap supplies `E₁`; that
search was not exhaustive.

**Lean** (`code/lean/CertifiedGroundStates/`, axioms `propext`, `Classical.choice`, `Quot.sound`; checked by an
independent review, `supplementary/rigorous-rg/review-01.md`):

- `GapVariance.lean`, `Certificate.lean`: the displayed bounds for a Hermitian matrix with
  `CertifiedGaps.GapGT`, for an unnormalized vector with enclosed energy and variance.
- `EnergyMonotone.lean`: `E₀(q)/q ≥ E₀(p)/p` for even `p ≤ q` on every `RPRing` (no
  divisibility needed).
- `CollatzWielandt.lean`: for a real symmetric matrix with nonpositive off-diagonal entries and
  a positive vector `v` with `ℓ v ≤ H v`, the quadratic form is `≥ ℓ`.
- `SpinOneCollatzWielandt.lean`: `spectrum_ge_of_collatzWielandt`, for even `L`: a positive
  vector `v` with `ℓ v ≤ H′ v` entrywise, `H′ = rotated L` the sublattice-rotated integer
  matrix (`rotatedZ_apply` gives its entries), implies `ℓ ≤ spectrum L m` for every `m`. So
  hypothesis (ii) below reduces to the entrywise inequality that the script checks; the match
  between the script's packed basis states and `Fin L → Fin 3` is by inspection.
- `Observable.lean`: `|⟨O⟩_ψ − ⟨O⟩_{ground}| ≤ 2‖O‖(√w + w)` from the weight bound `w`.
- `SpinOneGap.lean`: `Δ_L > 3/20` for even `L ≥ 56`, from the 56-site seed.
- `SpinOneObservable.lean`, `SpinOneSzFrame.lean`, `SpinOneString.lean`: a certificate bounds
  every ground-state expectation value (`Certified.ground_expectation`); the bridge between the
  Cartesian basis of `hamiltonian L` and the `S^z` basis of the integer matrix `hamiltonianZ L`
  (`trialBounds_of_sz`, the unit eigenvector `groundZ L m₀`); `S^z_a S^z_b` and the string
  operator as diagonal matrices of norm `≤ 1` (`Certified.string_order`).
- `RingMPS.lean`: translation-invariant ring matrix-product states `ringMPS A L` with real
  tensors; `nsq = Tr T^L`, expectation of a diagonal product observable as the trace of a product
  of weighted transfer matrices, and `⟨H⟩ = L·Tr(E_h T^{L−2})` for every `ringHamiltonian`.
- `RingMPSVariance.lean`: `⟨H²⟩` of a ring matrix-product state for a real bond matrix
  (`nsq_ringHamiltonian_mulVec_ringMPS`: same-bond, two overlapping and `L − 3` disjoint terms),
  and `trialBounds_ringMPS`: for tensors `A` in the `S^z` basis, three inequalities between
  traces of explicit matrices built from `A` imply `TrialBounds` for
  `szFrame L *ᵥ ringMPS A L`. So hypothesis (iii) below is now a statement of finite matrix
  arithmetic about the stored tensors; what the interval script checks is exactly that
  arithmetic (the match between the script's formula and the Lean formula is by inspection, and
  the generated chains still state (iii) for an arbitrary vector).
- `SpinOneEnergyDensity.lean`: `energy_density_upper`, the energy of one trial vector on a ring
  of `q` sites bounds `E₀(p)/p` from above for every even `p ≤ q`.
- `SpinOneTrial.lean`: the step lemmas and the chain for the bond-dimension-26 integer state.
- `SpinOneTrialD100.lean`, `SpinOneTrialD64.lean`: the chains for the optimized states, written
  by `scripts/chain_lean.jl` from the stored moment bounds (no constant typed by hand; Lean
  rechecks every inequality with `norm_num`).

**Result for the spin-1 Heisenberg ring, optimized state of bond dimension 100**
(`D100.Inputs.certified_56 … certified_1024`, `D100.Inputs.energy_per_site_lower`). Hypotheses
(`D100.Inputs`): (i) and (ii) as below; (iii) the energy and variance bounds of one vector per
length. The vectors are the ring states `Tr(A_{s₁}⋯A_{s_N})` of the tensor found by a
floating-point VUMPS run (`scripts/vumps_spin1.jl`, `results/spin1_umps_D100.json`); the state is
*defined* by the stored binary64 entries, read as exact rationals, so no property of the
optimization is assumed.

| `L` | `E₀(L) ≥` | `E₀(L) ≤` | width | weight outside the ground state `≤` |
|---|---|---|---|---|
| 56 | −78.4831223340 | −78.4831217759 | 5.6e-7 | 3.72e-6 |
| 64 | −89.6949829757 | −89.6949823341 | 6.5e-7 | 4.28e-6 |
| 128 | −179.3899582340 | −179.3899569566 | 1.3e-6 | 8.52e-6 |
| 256 | −358.7799164678 | −358.7799139131 | 2.6e-6 | 1.71e-5 |
| 512 | −717.5598329356 | −717.5598278263 | 5.2e-6 | 3.41e-5 |
| 1024 | −1435.1196658712 | −1435.1196556527 | 1.1e-5 | 6.82e-5 |

So the ground energy of the ring of 1024 spins is known to eight significant digits (relative
width `7e-9`) and the
stored state has fidelity `≥ 0.99993` with the true ground state, given (i)–(iii). 
**Energy density, every length** (`D100.Inputs.energy_density_decimal`, `SpinOneWindow.lean`).
For every even `L ≥ 1024`:

    −1.4014840488 ≤ E₀(L)/L ≤ −1.4014840336,

so the energy density of the infinite chain lies in this interval of width `1.5e-8` (the
accepted numerical value is `−1.401484039`). Lower bound: the variance bound at 1024 sites and
monotonicity of `E₀(L)/L`. Upper bound: the energy per site `≤ −1.401484033654` of the
bond-dimension-64 state on a ring of `q = 2^40` sites (one more certified input,
`scripts/energy_density_arb.jl`, 256-bit balls, 39 squarings per sector, 10 min); a ring of
`L q` sites is cut into `L` blocks at a cost of at most `3` per block
(`RingSubadditive.lean`, `energy_density_upper_all`, any Hermitian bond), and monotonicity
brings the bound down to `L`. The limit itself is not defined in Lean; the statement is for all
even `L ≥ 1024`.

The bond-dimension-64 state gives the same table with weights
`1.0e-4 … 1.9e-3` (`D64.Inputs`).

**String order in the true ground state** (`D100.SzInputs.string_order_64 … _1024`). One more
certified input per length: enclosures of the string order parameter
`−⟨S^z_0 e^{iπ Σ_{0<k<r} S^z_k} S^z_r⟩` and of `⟨S^z_0 S^z_r⟩` at `r = L/2` in the stored state
(`scripts/string_order_arb.jl`, checked against a brute-force state vector at 8 sites). In a
lowest eigenvector of `hamiltonianZ L`:

| `L` | string order at `r = L/2` | `⟨S^z_0 S^z_{L/2}⟩` |
|---|---|---|
| 64 | [0.37017, 0.37847] | [−0.0031, 0.0052] |
| 128 | [0.36847, 0.38018] | [−0.0059, 0.0059] |
| 256 | [0.36603, 0.38262] | [−0.0083, 0.0083] |
| 512 | [0.36258, 0.38607] | [−0.0118, 0.0118] |
| 1024 | [0.35768, 0.39097] | [−0.0167, 0.0167] |

The value in the stored state is `0.37432512` for `L ≥ 256`; the width is `2√w + 2w` from the
fidelity bound. So the ground state of the ring of 1024 spins has string order at least `0.357`
at distance 512 while the spin correlation there is at most `0.017` in modulus: hidden order
without conventional order, on finite rings. Nothing is claimed for the infinite chain.

Status of (iii) for these states: `scripts/umps_moments_arb.jl`, Arb ball arithmetic at 128 bits
on exact integer transfer blocks, outward-rounded decimals in `results/spin1_umps_D100_moments.json`
and `…_D64_moments.json` (with script and tensor hashes, package versions). Checks: on the
bond-dimension-26 integer state the balls contain the exact rational energy and variance (rerun
by me, 18 s); the floating-point evaluator agrees to 10 digits in the energy and to `1e-5`
relative in the variance; `--full` (all charge sectors, no use of the `c ↔ −c` symmetry) was run
only on bond dimension 26. Run time 24 min on 4 cores for bond dimension 100. Trusted base:
FLINT/Arb, GMP, the script. Not kernel-checked. Independent review:
`supplementary/rigorous-rg/review-02.md`. It read the script line by line, reproduced the
bond-dimension-64 run bit for bit, and compared both states at `N = 6, 8, 10, 12` with an exact
brute-force state vector that shares no code with the script (all 16 values inside the
enclosures). It did not rerun bond dimension 100 at the production lengths. It found a wrong
sentence in this file (corrected) and that the script's internal `norm` ball is off by a common
power of two, which cancels in every stored ratio.

**Earlier result, bond-dimension-26 integer state** (`ChainInputs.certified_64 … certified_1024`,
`certified_56`, `energy_per_site_lower`). Hypotheses: (i) the 56-site purity seed; (ii) every
eigenvalue of the 16-site ring is `≥ −22.446808`; (iii) energy and variance bounds for trial
vectors at 56 sites, at 64 sites, and at the length `L` of the conclusion.

| `L` | `E₀(L) ≥` | `E₀(L) ≤` | weight of the trial vector outside the ground state `≤` |
|---|---|---|---|
| 56 | −78.485975 | −78.48300989 | 0.01977 |
| 64 | −89.698244 | −89.69485728 | 0.02258 |
| 128 | −179.396488 | −179.38970946 | 0.04616 |
| 256 | −358.792976 | −358.77941892 | 0.09690 |
| 512 | −717.585952 | −717.55883784 | 0.21518 |
| 1024 | −1435.171904 | −1435.11767569 | 0.55219 |

For `L ≥ 128` the lower bound on `E₀(L)` is monotonicity from 64 sites; the new information at
those lengths is the weight bound. For every even `L ≥ 56`, `E₀(L)/L ≥ −1.4015353` (the value in
the thermodynamic limit is `≈ −1.401484`).

Status of the hypotheses:

- (i) existing certified seed (`data/models/blbq_lifted_seed`, point `theta_0`).
- (ii) `scripts/cw_certify_spin1.jl`: zero violations over all `3¹⁶` basis states
  (`results/cw_spin1_n16.log`). Floating point proposes the positive vector; the inequality is
  checked in `Int128` without rounding. The reviewer reproduced the 8- and 12-site energies
  independently and the `m = 0` sector at 16 sites.
- (iii) for the bond-dimension-26 integer matrix-product state of the upstream spin-1
  certificate (a hand-built state, **not the output of a DMRG run**): exact integers
  (`scripts/trial_moments_exact.jl`, `results/spin1_trial_moments.json`), decimal bounds in exact
  rationals (`scripts/certificate_chain.jl`). The reviewer matched the integers against brute
  force for `N = 4…8`. Not kernel-checked; the Lean statements quantify over an arbitrary vector
  with these bounds, and the identification with the matrix-product state is not formalized.

Known weaknesses: the stored log and JSON carry no source hashes or run metadata yet; the Lean
constants were typed from the script output (the reviewer confirmed they match); there is no
`check.jl`.

**Honest limits.** At fixed bond dimension `σ²` grows linearly with `N`, so the weight bound
degrades linearly in `N` (for bond dimension 26, 0.55 at 1024 sites says almost nothing; for
bond dimension 100 the bound stays below 1 up to about `10⁷` sites, if the moments were
computed there). The bounds scale as `σ²/Δ²` and the certified
`Δ = 0.15` is well below the true gap `≈ 0.41`. Statements about the state in the thermodynamic
limit need a local argument (open).

**Open on this route.** Kernel-check (iii) or formalize the transfer-matrix formula for `⟨H²⟩`;
statements about local observables in the limit; the Ising
chain at `g = 1/4`, `h = 1/20`, where the gap is proved inside Lean, so that the whole statement
could be kernel-checked; floating-point diagnostics used to find the budget are in
`scripts/collatz_wielandt_spin1.jl` and `scripts/trial_variance.jl`.

## A bond-averaged observable at every even length ≥ 128: the biquadratic bond expectation (one-sided)

The fidelity bound degrades with `L`, but a bond expectation in the ground state can be bounded
uniformly in `L` from energies alone. For `λ ≥ 0` the ring `H^λ_L = H_L − λ B_L`,
`B_L = Σ_j (S_j·S_{j+1})²`, is again reflection positive, so its ground energy per site is
monotone along even lengths, and for the ground state `φ` of `H_L`

    ⟨φ, B_L φ⟩ ≤ (E₀(H_L) − E₀(H^λ_L))/λ ≤ (u − a/L₁)/λ · L      (even L ≥ L₁),

with `u` an upper bound on the energy density and `a` a lower bound on the spectrum of
`H^λ_{L₁}`. The latter comes from the same variational certificate, with the gap of `H^λ_{L₁}`
obtained by perturbation (`GapStability.lean`: gap `≥ 3/20 − 3λL₁`). All of this is proved in
Lean (`SpinOneBiquadratic.lean`, `biquadratic_upper_of_seed`).

Instance (`SpinOneBiquadraticD100.lean`, `D100.Inputs.biquadratic_upper_decimal`): with
`L₁ = 128`, `λ = 1/20000` and the `D = 100` state as trial vector of `H^λ_128`
(Arb enclosure `E ∈ [−179.4051285806, −179.4051285805]`, `σ² ≤ 6.4078395e-7`,
`results/spin1_umps_D100_biquadratic_M20000.json`),

    (1/L) ⟨Σ_j (S_j·S_{j+1})²⟩_ground ≤ 2.3716      for every even L ≥ 128.

The variational value in the trial state is `≈ 2.37057`, so the bound is within `10⁻³` of the trial-state value (there is no certified lower bound near it at all lengths; float exact diagonalization gives 2.444, 2.416, 2.400, 2.390 at 8–14 sites, so `L ≥ 128` cannot be dropped).
`λ = 1/10000` gives `2.3724`, `λ = 1/5000` is worse. Status: Lean theorem conditional on the
`D100.Inputs`, the `2^40`-site energy, and the three inequalities for the trial vector of
`H^λ_128`, which are stated as hypotheses about an arbitrary vector `χ` (certified by
`scripts/biquadratic_moments_arb.jl`, checked against exact brute force at 6–10 sites in `review-04.md`,
`scripts/review/review04_bruteforce.jl`; the 128-site production run was not rerun; the identification of `χ` with the ring MPS is by inspection).
**One-sided only**: a matching lower bound would need `λ < 0`, where reflection positivity
fails; the only lower bound available at all lengths is the trivial `⟨X²⟩ ≥ ⟨X⟩² ≈ 1.964`
(not formalized).

## Route 1, closed loop: a matrix-product ground-state theorem with no hypotheses

For the Ising ring `H_L = −Σ Z_j Z_{j+1} − (1/4) Σ X_j − (1/20) Σ Z_j` (not integrable because
of the longitudinal field) every input of Route 1 is evaluated by the Lean kernel, so the
theorems `CertifiedGroundStates.Ising.ground_state_64`, `ground_state_1024`, `ground_state_65536`
(`code/lean/CertifiedGroundStates/IsingGroundState.lean`) have **no hypotheses** and depend only on `propext`,
`Classical.choice`, `Quot.sound` (no `native_decide`):

| `L` | `E₀(L) ≥` | `E₀(L) ≤` | weight of the state outside the ground state `≤` |
|---|---|---|---|
| 64 | −68.178931564 | −68.178931213 | 8.923e-7 |
| 1024 | −1090.862905011 | −1090.862899413 | 1.428e-5 |
| 65536 | −69815.225920708 | −69815.225562487 | 9.139e-4 |

Each theorem also states that the ground level is more than `0.392` below every other level.
The state is `ringMPS tensor L` with bond dimension 2 and the eight integer entries in the
file (a floating-point optimum rounded to five digits). The pieces:

- gap: `SeedKernel.Ising.ising_gap` (already in the repository; seed checked by the kernel);
- branch selection: Collatz–Wielandt on the ring of 6 sites, a 64-entry integer vector checked
  by `decide +kernel` (`IsingRing.lean`), then monotonicity of `E₀(L)/L`;
- moments: `RingMPSVariance.lean` reduces norm, `⟨H⟩`, `⟨H²⟩` to traces; `ListMatrix.lean` and
  `RingMPSKernel.lean` evaluate them on integer 4×4 matrices by binary powering inside the
  kernel (`O(log L)` products);
- generator: `scripts/ising_ground_state_lean.jl` (chooses constants only; Lean rechecks all).

`lake build CertifiedGroundStates.IsingGroundState` takes about 10 s after the one-time 2 min build of
the seed. Limits: `L = 2^20` ran out of memory in the kernel; the model is deep in a gapped
phase (correlation length below one site), which is why bond dimension 2 suffices. Independent
review: `supplementary/rigorous-rg/review-03.md`, no error found.

## Why the argument is not circular

Dependencies run one way: spectra and traces of rings of at most 14 sites → the 56-site seed →
the gap `Δ` for every even `L ≥ 56`; the 16-site integer check → monotonicity → the coarse bound
`t`; the tensor → `E`, `σ²`; the three together → the interval for `E₀` and the weight bound.
Three places can look circular:

1. **The seed uses a matrix-product state.** The seed (`code/models/blbq_lifted_seed`) takes from
   its bond-dimension-40 state only the upper bound `E₀(112) < −112 · 1.401483`. That is the
   variational principle, true for any nonzero vector; closeness of a trial state to the ground
   state is a conclusion here and never a premise of the gap. No file of the seed refers to this
   directory.
2. **The certificate feeds its bound back into itself.** Each step proves: if `x ≤ t < Δ` then
   `x ≤ σ²/(Δ − t)`. The start (`t = 0.081` at 56 sites) comes from the 16-site ring and not from
   the variance, so this is a finite chain of implications (`h1`, then `h2` from `h1`, in
   `Inputs.lower_56`). Assuming a small `t` without such a start would be circular.
3. **Long rings use lower bounds of shorter rings.** The lengths strictly increase from 16.

Lean excludes circularity inside the proofs, but not a conclusion hidden in a hypothesis. The
spin-1 hypotheses are two purity bounds at the 56-site seed, one energy bound at 16 sites, and `E`
and `σ²` of one vector per length; none mentions the ground energy of a long ring or an overlap
with its ground state. (The string-order, energy-density and biquadratic theorems add expectation
values of trial vectors only.)

The weak points are conditionality and independence, not circularity: the spin-1 inputs are
checked outside the Lean kernel, the identification of the hypothesis vectors with the stored
tensors is by inspection, and the code and all four reviews were produced by AI agents, which may
share blind spots. The Ising theorems have no hypotheses.

## Route 2 (explored, partly negative): tensor RG with a proved error per truncated step

**Setting.** Stack a tensor `A[l,r,u,d]` on itself vertically into `B`, truncate the doubled
horizontal bond with a projector `P`, `Q = 1 − P`. Write `z = Z^{1/V}` per coarse site, `z_P` for
the truncated network (what HOTRG computes) and `z_Q` for the network with `Q` on every bond.

**Statement supported by the evidence below (not yet written as a proof, not in Lean).** If
(a) the transfer matrix across a column of sites is positive semidefinite (reflection positivity
through sites), and (b) the row transfer matrices with `P` or with `Q` on every bond are
symmetric (true when `P` commutes with the reflection of the two layers), then on a torus with an
even number of coarse rows

    z_P − z_Q ≤ z ≤ z_P + z_Q .

Sketch: write `1 = P + Q` on every bond; with `M = V†V`, Hölder in the horizontal direction and
Hölder for symmetric matrices in the vertical direction bound each mixed term by the product of
the homogeneous ones, so `Z ≤ (z_P + z_Q)^V`; the same with `P = 1 − Q` gives the other side.

**What the computer says** (all Float64, `scripts/`):

- `chessboard_falsify.jl`: my first version of the claim assumed only reflection *symmetry* of
  the tensor. **That version is false**: 65–105 violations per 1000 random symmetric tensors on
  2×2, 4×2, 2×4 tori. With tensors satisfying (a): 0 violations in 15 000 trials on tori 4×2,
  2×4, 2×2, 3×2 (bond dimension 2 and 3), and the ratio `|z − z_P| / z_Q` reaches 1.0000, so the
  inequality is sharp.
- (a) is preserved by the truncation in the stacking direction (`W†MW`), so stacking in one
  direction only (squaring the row transfer matrix as a matrix-product operator) is covered at
  every step. `strip_doubling_ising.jl` does this for critical 2D Ising. **The bound is then
  useless**: `z_Q / z_P` is 0.1–0.35 at bond dimension 8–16 and the enclosure is lost. Reason:
  the all-`Q` network puts the column transfer matrix in its next eigenvectors, whose eigenvalue
  is comparable to the largest on a short circumference. The chessboard bound is first order in
  an `ℓ¹`-type discarded mass, while the true HOTRG error is second order.
- `hotrg_bound_ising.jl` (isotropic HOTRG, alternating directions, crude bound
  `z_Q ≤ ‖QBQ‖_HS`): the enclosure contains Onsager's value at bond dimension 4, 8, 12 (width
  3·10⁻³ at 12). **This is not covered by the statement**: after a truncation in one direction,
  positivity (a) in the other direction requires the projector itself to be reflection positive,
  which the HOSVD projector is not in general.

**Structure found.** On the doubled bond `V ⊗ V ≅ End(V)` the layer swap is the transpose,
reflection-positive bond operators are completely positive maps (the two-layer density matrix
`ρ` is one, in Kraus form), and a projector preserves reflection positivity in both directions
iff it is a completely positive orthogonal projector, i.e. a conditional expectation onto a
`*`-subalgebra of `End(V)`. So "reflection-positive HOTRG" would coarse-grain the bond *algebra*.
Whether such truncations are accurate enough is open.

**Assessment.** A rigorous a posteriori bound for a truncated tensor-RG step exists in this
form, but it is weak, and it does not reach the isotropic scheme. Making it second order (so that
it sees the discarded weight rather than its square root) is the real problem. Parked; route 1
has priority.

## Route 3 (feasibility only): the doubling argument on a 2D classical torus

Memo: `supplementary/rigorous-rg/classical-2d-doubling.md`. For a nearest-neighbor classical
model on an `L×M` torus with symmetric row and column transfer matrices, the two purities of
the tori `L₀×M₀`, `2L₀×M₀`, `2L₀×2M₀` would give a mass gap `log|λ₀/λ₁| > m` of the row
transfer matrix for every even `L ≥ L₀`: a doubling step with a proved bound, applied to a 2D
tensor network. It is not a truncating tensor RG and cannot reach a critical point.

- Lean: `CertifiedGroundStates/DiscreteChain.lean` restates the chain with the moment bounds assumed only
  at `β₀ 2^k` (the existing theorems assume them at every real `β`) and proves
  `CertifiedGaps.Torus.massGT_of_chain` for an abstract family `Z(L, M) = Σ λ_i(L)^M`. The
  classical model itself (the torus network and its two transfer matrices) is **not** formalized.
- Floating point only (`scripts/torus_doubling_ising.jl`): for 2D Ising, seeds with `L₀ ≤ 6` are
  admissible where `ξ ≲ 2–3` (for example `K = K_c`, `h = 0.1`: seed `(6, 6)`, `m ≈ 0.66`
  against `≈ 0.97` for the width-6 cylinder); the smallest admissible seed is about
  `2.5ξ × 4ξ`; zero field below the critical temperature fails, as it must.
- Not checked: whether explicit mass bounds of this kind already follow from the
  Dobrushin–Shlosman finite-volume criteria. No certified result here.

## Foundations (30%)

- Formalize Ebel–Kennedy–Rychkov Theorem 3.1 (monotone master function, Key Lemma 2.4, one
  finite interval check): the first machine-checked tensor-RG theorem. Not started.

## Layout

- `code/lean/CertifiedGroundStates/`: Lean library (`lake build CertifiedGroundStates`, opt-in).
- `scripts/`: Julia scripts; each header says whether it is a certificate or a floating-point
  diagnostic.
- `results/`: stored outputs of the certified computations.
- `README.md`: this memo.
- `supplementary/rigorous-rg/`: working draft, reviews, literature surveys, and
  `explainer-zh.html`, an illustrated explanation in Chinese (open in a browser).
