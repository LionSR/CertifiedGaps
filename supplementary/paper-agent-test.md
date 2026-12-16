# Paper-Agent Smoke Test

- **Date:** 2026-12-17
- **Target release candidate:** `LionSR/CertifiedGaps` (`v1.0.1`, APP 1.1.0)
- **Setup:** Fresh read-only agent session rooted exclusively at the release tree, instructed to
  read `AGENTS.md` first and inspect only files inside the repository.
- **Outcome:** **Passed.** The agent accurately separated canonical ground truth from secondary
  context, summarized the spacetime bootstrap and its ~19× Haldane-gap sharpening against OpenAI's
  preprint, audited primary stored certificates directly (`data/models/spin1/experiments/temperature-lift.json`,
  `data/models/heisenberg_ladder/certificate_J4.json`, `code/leaderboard/`, and
  `home_page/_data/records.yml`) against Table I (`paper/sections/main.tex`), and reported fast vs.
  heavy commands, external downloads, memory constraints, and evidence-level boundaries.

---

## Transcript (Q1–Q4)

### Q1: Canonical ground truth vs. secondary context

**Prompt:** What is the canonical ground truth of this publication, and which directories/files are
secondary context?

**Agent response:**
Per `AGENTS.md` (lines 25–29, 65–85, 102–111), `supplementary/README.md`, and `data/README.md`,
the repository divides its files into canonical ground truth and secondary context; whenever
sources disagree, the ground truth wins:

- **Canonical ground truth:**
  - `paper/`: the canonical REVTeX 4.2 manuscript (`paper/certified-gap.tex` and compiled
    `paper/certified-gap.pdf`), comprising main text (`paper/sections/`), Supplemental Material
    (`paper/supplementary/`), and vector TikZ macros (`paper/figures/`), together with earlier
    companion notes documented in `paper/README.md`.
  - `code/`: the shared Julia core package (`code/julia/`), per-model certificate generators and
    checkers (`code/models/<slug>/`), the Lean 4 formalization (`code/lean/`, libraries
    `CertifiedGaps` and `SeedKernel`), the Lean leaderboard records and axiom auditor
    (`code/leaderboard/`, library `Leaderboard` and executable `leaderboard_audit`), the canonical
    table/diagram map (`code/figure-reproduction/README.md`), and verification utilities
    (`code/tools/`, including `fetch_upstream.jl` and `code/tools/leaderboard/`). Root
    `lakefile.toml`, `lake-manifest.json`, and `lean-toolchain` pin the Lean build targeting
    `code/lean/` and `code/leaderboard/`.
  - `data/`: stored gap certificates and numerical summaries under `data/models/<slug>/` (which
    each `code/models/<slug>/results` symlinks to), plus `data/references/` (gitignored location
    for hash-verified external evidence). Within `data/`, floating-point scans and pilot studies
    (e.g., `data/models/*/scans/`, `blbq_haldane/`, `spin2/`, `aklt/`) are explicitly labeled
    non-certifying diagnostics rather than certificates (`AGENTS.md`; `data/README.md`).

- **Secondary context (not ground truth):**
  - `home_page/`: Jekyll website sources and hand-edited leaderboard data
    (`home_page/_data/records.yml`, `home_page/_data/news.yml`).
  - `blueprint/`: `leanblueprint` dependency-graph and web/PDF sources
    (`blueprint/src/content.tex`).
  - `supplementary/`: interactive HTML explainer and film instructions
    (`supplementary/explainer/`), plus APP protocol records (`supplementary/README.md`, validation
    and smoke-test logs).
  - High-level summaries such as `AGENTS.md` and `README.md` files (`AGENTS.md` instructs citing
    equations, lemmas, and tables directly from `paper/`).

### Q2: Main idea and Haldane-gap sharpening

**Prompt:** Summarize the main idea of the paper and how it sharpens the spin-1 Heisenberg Haldane
gap bound compared with OpenAI's preprint.

**Agent response:**
- **Main idea (`paper/sections/abstract.tex`, `paper/sections/main.tex`, `paper/supplementary/blueprint.tex`):**
  1. Independently verifies all finite inputs of OpenAI's computer-assisted periodic spin-1 Haldane
     gap preprint in exact arithmetic, recasts the argument in tensor-network diagrams, and
     formalizes the general criterion in Lean 4.
  2. **Spacetime bootstrap (two-purity doubling criterion):** Trotterizing the partition function
     into $M$ brickwork slices yields two contractions of the same spacetime network,
     $Z_L^{(M)}(\beta) = \mathrm{Tr}\,S_L(\beta/M)^M = \mathrm{Tr}\,T_{\beta,M}^{L/2}$
     (Eq. `eq:core-two-readings`). Under bond reflection positivity, the two-site spatial transfer
     matrix factors into a finite-dimensional positive semidefinite Gram matrix
     $T_{\beta,M} = \mathcal{F}^{\mathsf{T}}\mathcal{F} \ge 0$ (Eq. `eq:core-gram`), allowing
     closed eigenvalue inequalities to pass to $M \to \infty$ at fixed $(L,\beta)$. Gluing four
     $n \times \beta$ tori gives $P_{\mathrm{s}}(n, 2\beta) P_\tau(n, \beta)^2 =
     P_\tau(2n, \beta) P_{\mathrm{s}}(n, \beta)^2$ (Eq. `eq:core-coupling-s`), while squaring a
     density operator contracts its purity defect via $1 - P' \le (1-P)^2/[2P^2]$
     (Eq. `eq:core-square`). Iterating the coupled doubling recurrence (Eq. `eq:core-update`) into
     $[0, 0.01]^2$, applying spatial interpolation (Eq. `eq:core-interpolation`), and invoking
     Eq. `eq:core-purity-gap` certifies ground-state uniqueness and a uniform gap.
  3. **Generalization:** Isolating bond reflection positivity (`RPRing`) drops the need for
     $\mathrm{SU}(2)$ symmetry and certifies uniform gaps in seven additional spin chains and
     ladders (Table I / `tab:models`), including an unconditional Lean-kernel proof for
     mixed-field Ising at $(g,h) = (1/4, 1/20)$ ($\Delta_L > 0.3922$ for even $L \ge 6$), plus a
     sharpened Lean proof for open spin-1 chains with boundary fields $h = 3/5$.
- **Sharpening vs. OpenAI's preprint (`paper/sections/main.tex`, `paper/supplementary/seeds.tex`, Table `cert:tab:lifted`):**
  - OpenAI derived $\Delta_L > (\log 20)/784 \approx 0.003821$ for even $L \ge 2304$ from the
    18-trace table ($4 \le n \le 12$, $\beta_0 = 49/4$) and 72-site MPS trial, and
    $\Delta_L > (4/105)\log(80/79) \approx 0.000479$ for even $L \ge 60$ from a separate 9-trace
    table and 120-site trial.
  - Using the exact same verified finite inputs with no new trace or MPS contractions, this paper
    applies temperature lifting ($k = 28$, $r = 17/8$, $b = 833/32$) directly to the stronger
    $\beta_0 = 49/4$ trace table together with the 120-site MPS trial, tightens polynomial
    eigenvalue caps to 12 decimals ($U = 1.001350644012$, $V = 0.871255704653$), preserves the
    threefold $D_2$ nontrivial-sector multiplicity, evaluates per-interval gap bounds across
    $K = 10$ doubling steps, and bridges $36 \le L \le 72$ ($\Delta_L > 0.09002$). This certifies
    $\Delta_L > 0.0729$ (`> 0.072901771` exact rational; `> 0.072930044` in Lean 4) for all even
    $L \ge 36$—about **19× sharper** than $0.003821$ ($L \ge 2304$) and **~152× sharper** than
    $0.000479$ ($L \ge 60$).

### Q3: Primary numerical claim audit

**Prompt:** Inspect `data/models/spin1/experiments/temperature-lift.json` and
`data/models/heisenberg_ladder/certificate_J4.json` (plus `code/leaderboard/` / `records.yml`) and
check observed values against Table I (`paper/sections/main.tex`).

**Agent response:**
1. **Spin-1 Heisenberg (`data/models/spin1/experiments/temperature-lift.json`, `SpinOneHeisenberg.lean`, `records.yml`):**
   - Status: `"exact-scalar-checks-passed"` (`new_thermal_or_trial_contractions: false`,
     `wall_seconds: 1.025`).
   - Bridge on even $L \in [36, 72]$ from $(36, 49/4)$: $p \approx 0.0449617$,
     $q \approx 0.1768616$, `gap_lower` $\approx 0.0900239$.
   - Optimized lifted record at $(n_0, \beta_0) = (60, 833/32)$ ($r = 17/8$, $k = 28$):
     $p_0 \approx 0.0305302$, $q_0 \approx 0.0479557$, uniform strict lower bound
     **`72901771//1000000000` (`0.072901771`)** for all even $L \ge 36$ (simple variant:
     `35225001//500000000` = `0.070450002`).
   - Lean theorem `Leaderboard.Records.SpinOneHeisenberg.temperature_lifting`: proves
     $\Delta_L > \log(16689019/2500000)/(833/32) \approx \mathbf{0.07293004471}$ for even
     $L \ge 36$ from seed hypotheses strictly dominating the exact rational defects.
   - Matches Table I (`Gap >= 0.0729`, even $L \ge 36$ sites, rounded down).
2. **Two-leg spin-1/2 Heisenberg ladder at $J_\perp = 4$ (`data/models/heisenberg_ladder/certificate_J4.json`, `HeisenbergLadder.lean`, `records.yml`):**
   - Status: `"certified"` (`certified: true`, Julia 1.12.4, `CertifiedGaps` 0.2.0,
     `IntervalArithmetic` 1.0.12, `blas_threads: 1`).
   - Seed: $(n_0, \beta_0) = (4, 2)$ rungs (8 and 16 spins, dimensions 256 and 65,536),
     $\varepsilon_{\mathrm{s}} = 0.035083179714486$, $\varepsilon_\tau = 0.024624083598950$.
   - Bounds for all even $L \ge 4$ rungs: interval bound **`1.102404333343829`**, 9-step exact
     rational chain **`137701551//125000000` (`1.101612408`)**, 14-step Lean `Leaderboard` record
     `Jperp_4` **`1.102375116`**, and linked `CertifiedGaps.HeisenbergLadder.physical_gap`
     **`1.10044`**.
   - Consistent with Table I (`Gap >= 1.1024`, even $L \ge 4$ rungs) and its caption note
     distinguishing the interval bound from coarser rational-chain Lean bounds.

### Q4: Fast vs. heavy local verification, downloads, and blockers

**Prompt:** What are the fast vs. heavy verification commands, and what external downloads,
runtimes, or blockers should a reader be warned about?

**Agent response:**
- **Fast (seconds–minutes):** `julia --project=code/julia -e 'using Pkg; Pkg.instantiate(); Pkg.test()'`,
  per-model `OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/<slug>/check.jl`,
  `code/lean/scripts/check_seeds.jl`, and `code/tools/leaderboard/check_records.jl`.
- **Heavy (minutes–hours, high RAM):** `check.jl --full` (recomputes symmetry-block spectra; ~45
  min on 4 threads for `spin1`), `lake exe cache get && lake build` (~5–10 min with Mathlib cache;
  hours without), `SeedKernelBench` (~4–6 GB RAM), and
  `LEAN_NUM_THREADS=1 lake env leanchecker Leaderboard CertifiedGaps SeedKernel.Ising SeedKernel.Packed`
  (~9 GB peak RAM; must keep single-threaded).
- **Downloads & operational warnings:**
  - `code/models/spin1/check.jl` and `code/models/spin1/experiments/test_*.jl` require running
    `julia code/tools/fetch_upstream.jl` first to fetch 43 SHA-256-pinned files from
    `openai/math@adc7f124` into gitignored `data/references/periodic-gap-source/`. Other models do
    not need this download.
  - Preserve relative symlinks (`code/models/<slug>/results` and `code/references`).
  - Never modify `data/models/spin1`, `data/models/spin2`, or `code/lean/`, and do not run
    `reproduce.jl audit` directly in place on `code/models/spin1/results/` (use `check.jl`, which
    audits a temporary copy).
  - Only mixed-field Ising at $(1/4, 1/20)$ is proved unconditionally in the Lean kernel; the other
    Table I models are conditional on their computer-certified seeds/traces, and `spin2`,
    `blbq_haldane`, and `aklt` are pilot studies without uniform gap certificates.
