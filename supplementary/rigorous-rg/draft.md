# Variational states as theorems: certified ground states from a certified gap

Working draft, not published and not for circulation. Every claim is tagged **[Lean]** (proved in
Lean 4, standard axioms only), **[kernel]** (Lean with all numerical inputs evaluated by the
kernel, no hypotheses), **[certified]** (exact or interval arithmetic outside Lean) or
**[float]** (floating-point evidence). Source of truth: `code/rigorous-rg/` and its `README.md`.

## Abstract

A DMRG or VUMPS run returns a matrix-product state and an energy, with no guarantee. We show
that a *certified spectral gap* turns such an output into theorems about the true ground state:
a two-sided bound on the ground energy, a lower bound on the fidelity, and enclosures of
ground-state expectation values. The inequality is Temple's; what is new is the supply of its
inputs for chains that are not frustration free, at lengths far beyond exact diagonalization,
and their formalization. For the spin-1 Heisenberg ring of 1024 sites the ground energy is
enclosed to relative width `7e-9`, a stored bond-dimension-100 state has fidelity at least
`0.99993` with the ground state, and the energy density is enclosed to `1.5e-8` at every even
length `L ≥ 1024`. For an Ising ring in tilted field the whole chain of reasoning, including
every number, is checked by the Lean kernel up to 65536 sites.

## 1. The certificate

For a Hermitian `H` with spectrum `{E₀} ∪ [E₀ + Δ, ∞)` and a vector with energy `E` and variance
`σ²`, the excess `x = E − E₀` satisfies `x(Δ − x) ≤ σ²`. If moreover `ℓ ≤ E₀` and
`E − ℓ ≤ t < Δ`, then

    E − σ²/(Δ − t) ≤ E₀ ≤ E,      1 − |⟨ψ₀|ψ⟩|² ≤ w := σ²/(Δ(Δ − t)),

and every observable with `‖O‖ ≤ 1` satisfies `|⟨O⟩_ψ − ⟨O⟩_{ψ₀}| ≤ 2√w + 2w`. **[Lean]**
(`Certificate.lean`, `Observable.lean`). The a priori bound `ℓ` cannot be dropped: two two-level
systems with the same `(E, σ², Δ)` have ground energies differing by `Δ − 2x` **[Lean]**
(`Sharpness.lean`).

## 2. Where the three inputs come from

1. **Gap, uniform in the length.** The spacetime bootstrap of this repository: reflection
   positivity plus two finite-ring purities. **[Lean]** from a **[certified]** seed; for the
   Ising point the seed is **[kernel]**.
2. **Branch selection.** On a reflection-positive ring `E₀(L)/L` is nondecreasing along even `L`
   **[Lean]** (`EnergyMonotone.lean`; from `Z_q ≤ Z_p^{q/p}` as `β → ∞`). So a lower bound on a
   *small* ring gives `ℓ` at every longer one. For the small ring: a Collatz–Wielandt bound, a
   positive vector `v` with `ℓ v ≤ H v` entrywise for a stoquastic representation **[Lean]**
   (sublattice rotation for spin 1), checked on all `3¹⁶` states in exact integers
   **[certified]**, or on `2⁶` states **[kernel]**. Then each certified length feeds the next
   (a chain of certificates).
3. **Energy and variance of a matrix-product state.** For the ring state
   `ψ = Tr(A_{s₁}⋯A_{s_L})`, norm, `⟨H⟩`, `⟨H²⟩` are traces of products of explicit matrices
   **[Lean]** (`RingMPS.lean`, `RingMPSVariance.lean`). Evaluation: exact integers / 128-bit
   balls on charge blocks **[certified]**, or integer 4×4 matrices by binary powering
   **[kernel]**.

## 3. Results

**Spin-1 Heisenberg ring** (given: the 56-site purity seed, the 16-site Collatz–Wielandt bound,
the interval enclosures of the moments of the stored states; all **[certified]**, the
deductions **[Lean]**):

- `Δ_L > 3/20` for even `L ≥ 56`.
- `E₀(1024) ∈ [−1435.1196658712, −1435.1196556527]`; the stored `D = 100` state has weight
  `≤ 6.82e-5` outside the ground state (`≤ 3.72e-6` at 56 sites).
- `−1.4014840488 ≤ E₀(L)/L ≤ −1.4014840336` for every even `L ≥ 1024`. The upper bound uses a
  block decomposition, `E₀(mq) ≤ m(E₀(q) + 3)` **[Lean]** (`RingSubadditive.lean`), and the
  energy of the `D = 64` state on `2^40` sites.
- String order at distance `L/2` in the true ground state: in `[0.3701, 0.3785]` at 64 sites
  and `[0.3576, 0.3910]` at 1024 sites, while `|⟨S^z_0 S^z_{L/2}⟩| ≤ 0.0052` and `≤ 0.0167`.
  Hidden order without conventional order, on finite rings.
- A bond-averaged observable at every even length `L ≥ 128` (one-sided; the restriction cannot be dropped, small rings exceed the bound): `(1/L)⟨Σ_j (S_j·S_{j+1})²⟩ ≤ 2.3716` in the ground state
  of every even ring of `L ≥ 128` sites (trial-state value `≈ 2.37057`). **[Lean]** from
  `E₀(H) − E₀(H − λB) ≥ λ⟨B⟩`, reflection positivity of `H − λB` for `λ ≥ 0`, and gap
  stability; **[certified]** moments of the `D = 100` state for `H − B/20000` at 128 sites.
  One-sided: the lower bound would need `λ < 0`, which is not reflection positive.

**Ising ring, `g = 1/4`, `h = 1/20`** **[kernel]**, no hypotheses
(`IsingGroundState.lean`): unique ground level separated by `> 0.392`;
`E₀(64) ∈ [−68.178931564, −68.178931213]`; an explicit integer `D = 2` state has weight
`≤ 8.9e-7` outside the ground state; likewise at 1024 and 65536 sites.

Four independent adversarial reviews (`review-01.md` to `review-04.md`; the fourth covers the string-order, energy-density and biquadratic parts; the bond-dimension-100 production runs were not rerun by any reviewer) found no error in the
theorems or enclosures and corrected two overstatements in the write-up.

## 4. Limits, stated plainly

- At fixed bond dimension `σ² ∝ L`, so the fidelity bound degrades linearly in `L`. This is the
  orthogonality catastrophe, not an artifact; statements at infinite length must be local
  (energy density: done; one bond observable, one-sided: done; general local observables: open).
- The bounds scale as `σ²/Δ²` with the *certified* gap, which for spin 1 is `0.15` against a
  true gap `≈ 0.41`.
- The spin-1 theorems are conditional on certified computations that the kernel does not
  check; the link between the interval script's formula and the Lean formula for `⟨H²⟩` is by
  inspection. Only the Ising instance is closed.
- The states come from a VUMPS run and hand-built integer states, not from a DMRG code; the
  certificate does not care how the tensor was found.
- This certifies the output of a variational method. It does not prove that DMRG converges.

## 5. What did not work

- **Tensor RG with a proved truncation error at criticality.** A two-sided bound
  `z_P − z_Q ≤ z ≤ z_P + z_Q` per coarse site holds when the column transfer matrix is positive
  semidefinite (my first version, assuming only reflection symmetry, was false; a random search
  found counterexamples) **[float]**, not written as a proof. At the critical point of 2D Ising
  `z_Q/z_P ≈ 0.1–0.35` at bond dimension 8–16, so the enclosure is useless there: the bound is
  first order in the *discarded singular value*, the true error is first order in the discarded
  *weight*. No rigorous critical fixed point was obtained.
- **Lattice gauge theory.** Not attempted.

## 6. Open

Local observables in the infinite chain; a kernel-checked instance for the Haldane chain; the
doubling argument for two-dimensional classical models (feasibility study in progress);
conditional-expectation truncations that preserve reflection positivity.
