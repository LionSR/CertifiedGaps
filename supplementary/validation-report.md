# Publication Validation Report (stage: full)

- **Protocol:** Agentic Publication Protocol (`agentic-publication-protocol`) `1.1.0`
- **Repository:** `https://github.com/LionSR/CertifiedGaps`
- **Target release tag:** `v1.0.1` (`version: "1.0.1"`)
- **Paper:** *Bridging Gaps with Tensor Networks: From the Haldane Gap and Beyond*, Sirui Lu (2026),
  `arXiv:2611.11049` (`paper/certified-gap.tex`, compiled as `paper/certified-gap.pdf`)
- **Validated at:** `2026-12-17`
- **Result:** `passed`

---

## Passed checks

1. **Required APP 1.1.0 structure & metadata:**
   - Root files `AGENTS.md`, `CLAUDE.md` (`@AGENTS.md`), `README.md`, `LICENSE` (CC BY 4.0 for
     manuscript/notes; MIT for code/data), and `CITATION.cff` are present.
   - Top-level APP directories `paper/`, `code/`, `data/`, `environment/`, and `supplementary/`
     are present and organized per `PROTOCOL.md`.
   - `AGENTS.md` frontmatter and required sections (`Identity`, `Paper Summary`, `Key Results`,
     `Where to Look`, `Reader-Help Operating Mode`, `Citation`) pass the registry validator
     (`review.compliance(agents_md, "v1.0.1")` returned `0` issues), with `arxiv_id: "2611.11049"`
     and `version: "1.0.1"` matching tag `v1.0.1`.
2. **Factual & cross-document consistency:**
   - Paper title, author, `arXiv:2611.11049`, BibTeX citation, and release status agree identically
     across `AGENTS.md`, `README.md`, `paper/README.md`, and `CITATION.cff`.
   - `code/figure-reproduction/README.md` maps every table in `paper/certified-gap.tex` (Table I /
     `tab:models` and Supplemental Tables S1–S6) plus the inline TikZ diagrams (`paper/figures/`)
     to exact verification commands, stored certificates, and runtimes, and includes quick
     claim-check entries for all headline numerical claims.
3. **Path, link, and symlink integrity:**
   - Every relative Markdown link in `AGENTS.md`, `README.md`, `code/figure-reproduction/README.md`,
     `data/README.md`, `environment/README.md`, and `supplementary/README.md` resolves cleanly from
     the repository root (`0` broken links).
   - Relative symlinks `code/models/<slug>/results -> ../../../data/models/<slug>` and
     `code/references -> ../data/references` are intact.
4. **Executable local & CI verification (Julia 1.12.4, macOS + Ubuntu CI):**
   - Fast certificate checkers passed locally (`OPENBLAS_NUM_THREADS=1 julia --project=code/julia`)
     across all 7 standalone model families in Table I:
     - `heisenberg_staggered_field/check.jl`: all 5 certificates & summary verified.
     - `dimerized_heisenberg/check.jl`: 3/3 testsets passed (including `delta=1//2` bound
       `0.53479...` and coupled seed `0.65729...`).
     - `spin1_dimerized/check.jl`: 2/2 certificates verified (`delta=9//10` interval `0.52880...`).
     - `spin1_largeD/check.jl`: Stage 1 (9/9), fresh $L=6$ spectra (118/118), and Stage 2 finite
       bridge (1/1, $D=4$ space-lift `0.89942...`) passed.
     - `heisenberg_ladder/check.jl`: passed in 2.23 s (hashes, frame, RP, certificates, Lean seed,
       exclusions, continuations, README claims).
     - `two_leg_tfim/check.jl`: all 4 certificates verified (`g=3` interval `0.63687...`, `g=4`
       `2.54662...`).
     - `tfim_longitudinal/check.jl`: all 30 certificates verified.
   - Lean seed consistency (`code/lean/scripts/check_seeds.jl`): passed (`all Lean seeds are implied
     by the certificates`, all 43 Lean seed points checked).
   - Leaderboard validator (`code/tools/leaderboard/check_records.jl`): passed across all 67
     records (`1` lean-unconditional, `2` lean-conditional, `60` certified, `4` target).
   - GitHub Actions CI on `main`: `Kernel re-check` (`kernel-check.yml`, Lean 4 + `leanchecker`)
     and `Check certificates` (`certificates.yml`, including `spin1` upstream fetch + audit) are
     both green.
5. **Privacy and confidentiality sweep:**
   - Scanned repository text and source files for API keys, tokens (`ghp_`, `sk-`, `AIza`), and
     private absolute filesystem paths (`/Users/`): `0` leaks found. Author correspondence email
     appears only in the canonical LaTeX manuscript header (`paper/certified-gap.tex`).
6. **Fresh paper-agent smoke test (`supplementary/paper-agent-test.md`):**
   - Completed in an isolated read-only session rooted at the release candidate; accurately
     identified ground truth vs. context, summarized the spacetime bootstrap and ~19× Haldane-gap
     sharpening, audited exact stored certificate numbers (`0.072901771` / `0.072930044` for spin-1
     Heisenberg; `1.102404333` for $J_\perp=4$ Heisenberg ladder) against Table I, and documented
     downloads, runtimes, and memory caveats.

---

## Issues needing changes

- **Errors:** `0`
- **Warnings:** `0`

## Manual verification / heavy-compute notes

- Full spectral replays (`check.jl --full`, including ~45 min 4-thread `spin1` recomputation) and
  full single-threaded `leanchecker` (~9 GB peak RAM) were not re-executed during this lightweight
  pre-release check; both are verified continuously on `main` via GitHub Actions (`certificates.yml`
  and `kernel-check.yml`).
- Running `code/models/spin1/check.jl` and `code/models/spin1/experiments/test_*.jl` requires first
  fetching the 43 SHA-256-pinned external files from `openai/math@adc7f124` via
  `julia code/tools/fetch_upstream.jl` (documented in `data/README.md` and
  `code/figure-reproduction/README.md`).

## Public-release blockers

- None.

## Author approval

- **Approving author:** Sirui Lu (`@LionSR`)
- **Approval date:** 2026-12-17
- **Approval statement:** Sirui Lu reviewed and approved release `v1.0.1` of `LionSR/CertifiedGaps`
  as a verified Agentic Publication Protocol (APP 1.1.0) publication for listing on
  `agenticpapers.app`.
