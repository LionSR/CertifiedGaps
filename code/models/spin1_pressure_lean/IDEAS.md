# Route analysis: the pressure comparison of the spin-1 chain in Lean 4

## Goal

`spin1_all_lengths` certifies $\Delta_L\ge7/20$ for the periodic spin-1 Heisenberg chain at
every length. Its seed at $(n_0,\beta_0)=(8200,1685)$ is not computed: it follows from a finite
comparison of partition functions on a grid (its `METHOD.md`, Sections 3–5), checked in Julia
with interval arithmetic, and from proofs on paper. The Lean record of the model would take the
two seed defects $10^{-257}$ and $2\cdot10^{-257}$ as hypotheses, which hides the entire
argument. The goal is a Lean proof of the comparison, so that the hypotheses become statements
about finite rings that can each be examined alone.

No larger bound is sought. The value $7/20$ is the one of `spin1_all_lengths`.

## Candidate routes

1. **Everything in Lean.** The inputs are twisted traces through 16 sites from stored level
   enclosures, a matrix-product trial energy on 16402 sites, and momentum trial energies on
   rings of 60 to 224 sites. Each is a large exact or interval computation over stored
   tensors, and the triplet arguments (Sections 6–8) need $\mathrm{SU}(2)$ representation
   theory and a Perron–Frobenius argument for a strand network. None of this exists in
   `code/lean/`. Out of reach here.
2. **The comparison in Lean, the inputs as hypotheses.** The comparison is elementary: power
   sums with a cap, a maximum argument on a rectangle, and $64\cdot81$ numerical inequalities.
   The inequalities involve exponentials of rationals and real powers $u\mapsto3(u/3)^r$,
   which the kernel cannot evaluate, so each move needs integer witnesses.
3. **Multiplicity one in space.** The spatial inequality with one in place of three holds for
   every reflection-positive ring and follows from the moment form of the Trotter traces,
   which is already in `code/lean/`. This would remove hypothesis 5 entirely.
4. **`native_decide` or floating point.** Not allowed for a record, and not needed.

## Cost

Route 2 has a fixed cost in the grid: 5184 moves, each with a few enclosures of exponentials
and two logarithm witnesses, plus 121 trial weights on 18 rows. With fixed-point
exponentials of 30 digits (one halving and a Taylor polynomial of degree 40 in integers) the
kernel needs about two seconds per row; the cost does not depend on $n_0$ or $\beta_0$ beyond the grid.
The bounds $A_{ij}$ fall to $10^{-258}$, so they are stored as decimals with 30 significant
digits and the comparisons are relative: the checker tests
$`u\le10^{k}e^{l/W}`$ with a witness $(k,l)$ and then compares exponents with enclosures of
$\log10$, never forming $10^{258}$ times a 30-digit number where it can be avoided.
The subtraction of the trial band uses one common exponent $10^{1000}$.

Two things had to be found out during the work:

- A data module must not import Mathlib, and a literal with thousands of `^` does not
  elaborate in the default heartbeats; the data use `p10 k`.
- The interpolation of `METHOD.md` Section 5 compares $(1+A(l,t))^{h/l}$ with
  $1+3e^{-7t/20}$. To keep real powers out of the kernel the Lean proof uses
  $(1+A)^{h/l}-1\le(h/l)A+(h/l-1)A^2$ for $h\le2l$ (Bernoulli), which the grid satisfies. A
  cruder polynomial bound tried first fails at $40\to44$.

## Route 3: a negative result

With multiplicity one in space and three in time the comparison still closes, but
floating-point runs of the search of `spin1_all_lengths` give only (diagnostics, not
certified):

| mesh ratio of lengths | spatial multiplicity | $-\log z/\beta$ at $\beta=1685$ |
|---|---:|---:|
| as stored | 1 | 0.340 |
| 26/25 | 1 | 0.3403 |
| 51/50 | 1 | 0.3405 |
| 51/50 | 3 | 0.35156 |

The factor three in space is worth about 0.011 and a finer mesh does not recover it. A theorem
with hypotheses 1–4 only would give about 0.34, less than the 0.35 that is available, so no
certificate was built for it. The Lean lemmas for this route (`RPRing.hasSpatialCaps`,
`inputs_of_caps`) are kept: they prove hypothesis 5 with multiplicity one, and the triplet
version would follow from them once the transfer operator is known to have a threefold
second eigenvalue.

## Outcome

Route 2 was carried out. The Lean theorems
`Leaderboard.Pressure.SpinOne.gap_of_inputs` ($\Delta_L>0.350209$, even $L\ge8200$) and
`gap_even_of_inputs` ($\Delta_L>7/20$, even $L\ge40$) hold from five finite hypotheses and
`TripletFirst`, with all numerical work checked by the kernel in about three minutes. Route 3
is a negative result for the bound and a proved lemma for the structure. Route 1 remains
open: the natural next steps are a Lean proof of the triplet statements (hypotheses 3 and 5)
and kernel-checked inputs at $t_0$.

Hypothesis 4 requires the six band levels per trial energy to be different from the lowest
level and from the three levels reserved for the triplet. `spin1_all_lengths` obtains this
from the momenta: the reserved triplet lies at momentum $\pi$ (its Section 6) and the trial
states at other momenta (its Section 7).
