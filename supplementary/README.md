# Supplementary material

- [`explainer/`](explainer/): interactive ring and open-chain explanations, animation code, and
  instructions for the narrated films (served at `/explainer/` on the project website).
- [`validation-report.md`](validation-report.md): Agentic Publication Protocol (APP 1.1.0) full
  validation report for release `v1.0.1`.
- [`paper-agent-test.md`](paper-agent-test.md): fresh-session reader-agent smoke test verifying
  ground-truth identification, certificate inspection, and reproduction commands.
- [`general-spin/`](general-spin/): working note on spectral gaps for arbitrary spin
  ([PDF](general-spin/general-spin-gap.pdf), [source](general-spin/general-spin-gap.tex)), with its
  floating-point checks in [`checks.jl`](general-spin/checks.jl). It does not prove the Haldane gap
  for general integer $S$, and its ladder theorem is conditional on an unrefereed manuscript.

These files provide context and protocol records; the authoritative manuscript, code, and
certificate data live under `paper/`, `code/`, and `data/`.
