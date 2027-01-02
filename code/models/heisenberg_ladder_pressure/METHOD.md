# Method: a finite pressure comparison for the ladder

This document proves the bound of [`README.md`](README.md). The argument is the finite pressure
comparison of [`spin1_all_lengths`](../spin1_all_lengths/METHOD.md) (Sections 1 to 5 there),
written for a ring of cells with an internal reflection, with its momentum trials (Sections 6 and
7 there), and with multiplicity one in the spatial direction. Lengths count rungs and every ring
has an even number of rungs. The inputs are those of
[`heisenberg_ladder_lifted_seed`](../heisenberg_ladder_lifted_seed/METHOD.md): enclosed levels of
the twisted rings of at most 12 rungs and one matrix-product trial tensor. The momentum trials
add two tensors per coupling, of bond dimension 24 at $J_\perp = 1$ and 16 at $J_\perp = 2$
(`results/magnon_<id>.json`).

| What must hold | Where it is checked | Section |
|---|---|---|
| Shifted traces at $t_0$ have the stated upper bounds | `inputs`, `anchor`, `shifted_trace`, `base_row` | 3 |
| The trial state on the end ring has energy below $-Ns$ | `centered_trace`, `verify_end_ring` | 3 |
| The momentum trials have the stated energies | `Momenta`, `trial_data` | 7 |
| Both lists of rates pass the strict comparison | `Comparison.verify` | 2, 4 |
| The grid implies the gap for even $L \ge$ `start` | `verify_grid`, `Comparison.interpolate`, `chain_bound` | 5 |
| The rings below the grid | `short_rings` | 5 |

## 1. Two directions

Write $`Z_n(t) = \mathrm{Tr}\,e^{-tH_n}`$ and $E_n = \min \mathrm{spec}(H_n)$ for the periodic ladder of $n$
rungs with rung coupling $J_\perp > 0$ and unit leg coupling. Two facts are used.

**Space.** For fixed $t > 0$, every finite set of even lengths and every $\delta > 0$ there are
finitely many weights $w_i \ge 0$ with $`|Z_n(t) - \sum_i w_i^{n/2}| \le \delta`$ on that set. This is
Proposition 1 of the lifted-seed method at the trivial twist: in the reflection-positive frame the
Trotter approximation of the trace is $`\mathrm{Tr}\,(K^{\mathsf T} K)^{n/2}`$ with a real matrix $K$, and
the $w_i$ are the eigenvalues of $K^{\mathsf T} K$. The internal reflection
$F = \sigma^y \otimes \sigma^y$ of the rung enters only through that frame.

**Time.** For fixed even $n \ge 2$, $Z_n(t) = \sum_i e^{-tE_i}$ is a power sum in $t$. The largest
weight is simple, and the next one occurs at least three times: the ground state is a unique
singlet and the first excited energy is attained by a triplet with momentum $\pi$. Section 6 gives
the source and the hypotheses.

Both facts are unchanged by a shift of the energy by a constant per rung. For power sums of
nonnegative weights, $(\sum_i w_i^r)^{1/r}$ is nonincreasing in $r$, so $\log Z_n(t)/n$ is
nonincreasing in even $n$ (through the limit $\delta \to 0$). Dividing by $t$ and letting $t \to \infty$
gives $E_n/n \le E_N/N$ for even $n \le N$. Fix the end ring $N$ (16402 rungs), put $a = -E_N/N$ and

```math
F(n,t) = e^{-ant} Z_n(t), \qquad D(n) = -E_n/n - a, \qquad P(t) = \frac{\log F(N,t)}{Nt} .
```

Then $D(n) \ge 0$ for $n \le N$, $D(N) = 0$, and $F(n,t) \ge e^{ntD(n)} \ge 1$. The largest thermal
weight of $F(n,t)$ is $e^{ntD(n)}$. In the approximating sums every spatial weight of $F(n,t)$, that
is $(w_i e^{-2at})^{n/2}$, is at most $F(N,t)^{n/N} + o(1) = e^{ntP(t)} + o(1)$ as $\delta \to 0$, and for
every even $n \le N$

```math
\max\bigl(D(n), P(t)\bigr) \le \frac{\log F(n,t)}{nt} . \tag{1}
```

## 2. Capped power sums

**Lemma 1.** *Let $w_i \ge 0$ have sum at most $S$ and largest entry $g \le C$. If the largest of the
other entries occurs at least $m$ times among them, or if $m = 1$, then for $r \ge 1$*

```math
\sum_i w_i^r \le C^r + m^{1-r} (S - C)_+^r .
```

*Proof.* If $C \ge S$ the sum is at most $S^r \le C^r$. Otherwise the other entries are at most
$(S - g)/m$ and sum to at most $S - g$, so their $r$-th powers sum to at most
$(S-g)\,((S-g)/m)^{r-1}$, and the whole sum is at most $f(g) = g^r + m^{1-r}(S-g)^r$. The function $f$ is
convex with its minimum at $g = S/(m+1)$, so $f(g) \le f(C)$ if $g \ge S/(m+1)$. If $g < S/(m+1)$,
every entry is at most $g$ and the sum is at most $S g^{r-1} \le S (S/(m+1))^{r-1} = f(S/(m+1)) \le f(C)$.
$\square$

The certificate uses $m = 3$ in time (the triplet) and $m = 1$ in space. In space the lemma is
applied to the approximating weights and the bound passes to the limit $\delta \to 0$, because its
right-hand side is continuous and nondecreasing in $S$ and $C$.

**Lemma 2** (subtracting lower bounds on other weights). *Let $w_j \ge 0$ have sum at most $dS$ with
$S \le 4$ and $0 < d \le 1$. Let the largest entry $g$ satisfy $d \le g \le C$, let three further entries
equal the maximum $u$ of the entries other than $g$, and let distinct entries other than these four
be at least $d b_i$ for given $b_i \ge 0$. With $B = \sum_i b_i$ and $r \ge 1$,*

```math
\sum_j w_j^r \le C^r + 3\Bigl(\frac{(S - B - C)_+}{3}\Bigr)^r + \sum_i b_i^r .
```

*Proof.* Extend the $b_i$ by zeros to all entries $o_k$ outside the four, and put $R = d(S - B)$.
Since $o_k \ge d b_k$, $R \ge g + 3u + \sum_k (o_k - d b_k) \ge g + 3u$. Between $d b_k$ and $o_k \le u$ the
derivative of $x^r$ is at most $r u^{r-1}$, so

```math
\sum_j w_j^r \le g^r + \sum_i (d b_i)^r + 3u^r + r u^{r-1}(R - g - 3u)
\le g^r + \sum_i (d b_i)^r + 3\Bigl(\frac{R - g}{3}\Bigr)^r ,
```

the second step being the tangent inequality for the convex function $x \mapsto 3(x/3)^r$ at
$x = 3u$. The function $g \mapsto g^r + 3^{1-r}(R - g)_+^r$ is nondecreasing for $g \ge R/4$, and
$g \ge d \ge R/4$ because $S \le 4$; so $g$ may be replaced by $C$. Finally $d \le 1$ gives
$(R - C)_+ \le (S - B - C)_+$ and $(d b_i)^r \le b_i^r$. $\square$

These are the two lemmas of Section 3 of the spin-1 method. The spin-1 certificate has $m = 3$ in
space as well, from an argument for the strand network of the spin-1 chain. No such statement is
proved for the ladder, and none is used.

## 3. Initial upper bounds and the end ring

**Trace table.** For a shift $\kappa$ per rung and an inverse temperature $u$, `anchor` rebuilds the
bounds of the lifted-seed method on $`e^{-\kappa nu}\,\mathrm{Tr}\,e^{-uH_n(g)}`$ for the three twists and
the rings of 4 to $q$ rungs ($q = 12$ at $J_\perp = 1$, $q = 10$ at $J_\perp = 2$): complete verified
spectra for 4, 6, 8 rungs, and for the longer rings the enclosed levels plus the bound on the
weight of all other levels (its Lemma 2), raised from $\beta'$ to $u \ge \beta'$. The three
combinations of the twisted traces bound the sector moments $I_n, O_n, N_n$ of its Proposition 1,
which enter the untwisted trace with the multiplicities $1, 2, 3$. For each sector a polynomial
filter proves a cap $v$ on the numbers $\lambda$ of that sector. `anchor` rechecks the exact
inequality of every filter (`cap_valid`).

**Longer rings.** In one sector let $M$ bound the moment at $q$ and write $M = j v^q + b$ with an
integer $j \ge 0$ and $0 \le b < v^q$. The numbers $\lambda^q$ are nonnegative, at most $v^q$, and sum to
at most $M$, so they are majorized by $j$ copies of $v^q$ and one entry $b$. For even $n \ge q$ the
convex function $x \mapsto x^{n/q}$ gives

```math
\sum_\lambda \lambda^n \le j v^n + b^{n/q} .
```

Summing the three sectors with their multiplicities gives $`U_n(u) \ge e^{-\kappa nu} Z_n(u)`$
(`shifted_trace`); for $n \le q$ it is the bound of the table.

**End ring.** The trial tensor $A$ of the lifted seed has the norm transfer matrix
$E = \sum_s A^s \otimes A^s$ and the bond insertion $E_h$. On $N = 16384 + 2 \cdot 8 + 2$ rungs the
expectation of $H_N + sN$ in the unnormalized periodic matrix-product state, divided by $N$, is

```math
\mathrm{Tr}\bigl(E^8 (E_h + sE^2) E^8\, E^{16384}\bigr) .
```

`centered_trace` encloses it and `verify_end_ring` requires a negative upper endpoint. Then the
state is nonzero and $E_N < -Ns$, that is $a > s$, and for either sign of $s - \kappa$

```math
F(n, t_0) \le e^{-(s - \kappa) n t_0}\, U_n(t_0) \qquad (\texttt{base\_row}).
```

The insertion is centered (the term $sE^2$ is added) before the long power is contracted, as in
the spin-1 certificate: the error of $E^{16384}$ then multiplies the norm of the padded, centered
insertion. For centers $H, B$ of $E_h, E^2$ with radii $r_H, r_B$ the centered insertion is
enclosed with the radius $`r_H + s r_B + \gamma_4(\|H\|_F + s\|B\|_F) + 10 d^2\,\mathrm{TINY}`$,
$d = \chi^2$: the conversion of $s$ to binary64 is checked to be within $\gamma_1 s$, and the rounded
product and sum cost at most $\gamma_4$ on the absolute values, plus underflow. All other products
are the ball products of `TrialEnergy` (Frobenius radii, the bound $\gamma_{k+2}$ for inner dimension
$k$).

## 4. The finite comparison

Take a grid of even lengths $n_1 < \dots < n_M = N$ and of inverse temperatures
$t_0 = t_1 < \dots < t_K$. The certificate stores rates $x_n \ge 0$ with $x_N = 0$ and $y_t \ge 0$.
The claim is $D(n) \le x_n$ and $P(t) \le y_t$. Put

```math
\mu = \max\Bigl(0,\ \max_n (D(n) - x_n),\ \max_t (P(t) - y_t)\Bigr), \qquad G(n,t) = e^{-\mu nt} F(n,t) .
```

$G$ is $F$ for the energy shifted by $\mu$ per rung, so both facts of Section 1 hold for it. By the
definition of $\mu$ its largest thermal weight $e^{nt(D(n) - \mu)}$ is at most $e^{ntx_n}$, and its
spatial weights are at most $e^{nt(P(t) - \mu)} \le e^{nty_t}$ in the limit. Its values at $t_0$ are at
most the bounds of Section 3, because $\mu \ge 0$. The checker builds upper bounds $1 + A(n,t)$ on
$G(n,t)$, in increasing $t$ and then increasing $n$, each from one earlier entry by Lemma 1:

| Move | Earlier entry | Exponent $r$ | Cap $C$ at the earlier entry | $m$ |
|---|---|---|---|---|
| time | $(n, u)$, $u < t$ | $t/u$ | $e^{nux_n}$ | 3 |
| space | $(l, t)$, $l < n$ | $n/l$ | $e^{lty_t}$ | 1 |

With the earlier bound $A'$ the lemma gives $A(n,t) = C^r - 1 + m^{1-r}(A' - (C - 1))_+^r$, rounded
up, where $C^r$ is $e^{ntx_n}$ or $e^{nty_t}$. This also holds if $G < 1$. The binary64 search only
selects the earlier entry; `Comparison.verify` recomputes every step in interval arithmetic with
a lower bound for $C - 1$ in the subtraction.

The checker then requires, with strict inequalities,

- for every $n < N$ some grid time $t$ with $1 + A(n,t) < e^{ntx_n}$;
- for every grid time $t$ some grid length $n$ with $1 + A(n,t) < e^{nty_t}$.

**Claim.** $\mu = 0$. Suppose $\mu > 0$. The maximum is attained, and not at $n = N$ since
$D(N) - x_N = 0$. If $\mu = D(n) - x_n$, then $G(n,t) \ge e^{nt(D(n) - \mu)} = e^{ntx_n}$ for every $t$,
against the first requirement. If $\mu = P(t) - y_t$, then by (1)
$\log G(n,t)/(nt) \ge P(t) - \mu = y_t$ for every grid length $n$, against the second. $\square$

**Time moves from $t_0$ with momentum trials.** At the grid lengths with momentum trials
(the grid lengths from 42 to 390 rungs at $J_\perp = 1$, from 20 to 390 at $J_\perp = 2$) a time
move from $t_0$ uses Lemma 2 instead, with

```math
S = e^{-(s - \kappa) n t_0}\, U_n(t_0), \qquad d = e^{-(a + \mu - s) n t_0} .
```

Then $0 < d \le 1$ and $G(n, t_0) \le dS$. The ground weight of $G$ is
$g = d\,e^{-t_0(E_n + ns)} \ge d$, because $-E_n/n \ge a \ge s$, and $g \le C = e^{n t_0 x_n}$ as before. The
three further entries are the triplet at the gap: by Section 6 the first excited energy is the
lowest energy of the sector $S^z_{\mathrm{tot}} = 1$, so these three weights equal the maximum of
the weights other than $g$, and the triplet has momentum $\pi$. For each
$l$ of Section 7 six other eigenstates have shifted energy at most $\bar u_l$, so their weights in
$G$ are at least $d\,e^{-t_0 \bar u_l}$: six copies of $b_l = e^{-t_0 \bar u_l}$. Lemma 2 with $r = t/t_0$ gives

```math
A(n,t) = e^{ntx_n} - 1 + 3\Bigl(\frac{(A' - (C - 1) - B)_+}{3}\Bigr)^{t/t_0} + 6\sum_l e^{-t \bar u_l},
\qquad B = 6\sum_l e^{-t_0 \bar u_l} ,
```

with $A' = S - 1$ the base bound. The checker uses a lower bound for $B$ and an upper bound for the
last sum, both with the same numbers $\bar u_l$ (upper endpoints, used as exact binary numbers), and
requires $S \le 4$ at these lengths.

Hence the bounds $A(n,t)$ hold for $F$ itself. Nothing is assumed about the search.

## 5. From the grid to every even length

**Seed.** At $n_0 = 8200$ and the grid time $\beta_0$, both $n_0$ and $2n_0$ are grid lengths at most
$N$, so $F \ge 1$ there and

```math
1 - P_{\mathrm s}(n_0, \beta_0) = 1 - \frac{F(2n_0,\beta_0)}{F(n_0,\beta_0)^2} \le 2A(n_0,\beta_0), \qquad
1 - P_\tau(2n_0, \beta_0) = 1 - \frac{F(2n_0,2\beta_0)}{F(2n_0,\beta_0)^2} \le 2A(2n_0,\beta_0),
```

by $1 - (1+z)^{-2} \le 2z$. The checker compares twice the unrounded upper endpoints with the stored
defects, and the two-purity doubling criterion (the ladder is a reflection-positive ring,
`verify_rp`) gives the gap for every even $L \ge n_0$: `certified_gap_bound` in interval arithmetic,
and an exact rational chain of two steps on the grid $10^{-1100}$ followed by the uniform tail
estimate (`rational_gap_chain`).

**Between grid lengths.** For adjacent grid lengths $l < h \le n_0$ and even $l \le L \le h$, the
ground state and the triplet of the ring of $L$ rungs and the spatial monotonicity give, for every
grid time $t$,

```math
1 + 3e^{-t\Delta_L} \le e^{-LtD(L)} F(L,t) \le F(L,t) \le F(l,t)^{L/l} \le (1 + A(l,t))^{h/l} .
```

`Comparison.interpolate` finds for each pair a grid time with $(1 + A(l,t))^{h/l} - 1 < 3e^{-t\gamma}$,
where $\gamma$ is the claimed bound. This covers the even $L$ from the first grid length to $n_0$.

**Below the grid.** For 4, 6, 8 rungs the complete verified spectrum of the untwisted ring has
exactly one eigenvalue enclosure that reaches below $\bar E + \gamma$, where $\bar E$ is the smallest
upper endpoint. For the other even $L$ below the grid let $e \ge E_L$: the smallest upper endpoint
of the enclosed levels where levels are stored (10 and 12 rungs at $J_\perp = 1$, 10 rungs at
$J_\perp = 2$; each enclosure contains an eigenvalue), and the energy of the trial state on the ring
of $L$ rungs beyond (`ring_energy`). For an inverse temperature $u$
of the short list `bridge`,

```math
1 + 3e^{-u\Delta_L} \le e^{uE_L} Z_L(u) \le e^{u(e + \kappa L)}\, U_L(u) ,
```

and `short_rings` requires the right-hand side to be less than $1 + 3e^{-u\gamma}$ for one such $u$.

**Unique ground state.** Uniqueness holds on every even ring by Section 6, and also follows from
each of the three tests.

## 6. The triplet at the gap

The even ladder ring is a connected bipartite graph (the sublattices are the two checkerboard
colors), every coupling is positive, and the two sublattices carry the same total spin. These are
the hypotheses of Theorem 1 (Triplet first) of
[the general-spin note](../../../supplementary/general-spin/general-spin-gap.tex), which follows
the argument of Yuan, Li, Jiang and Qi for the spin-2 ring
([repository](https://github.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture)):
the ground state is a unique singlet, and the second eigenvalue in the sector $S^z_{\mathrm{tot}} = 0$ is
at least the lowest eigenvalue in the sector $S^z_{\mathrm{tot}} = 1$. So the first excited energy is
attained in a multiplet of spin at least one, which has at least three states.

Section 6 of the spin-1 method writes the proof out for the spin-1 ring. For the ladder it
simplifies: every spin is one strand, the embedding $W$ is the identity, and no pair symmetrizer
occurs. The steps are the same: after the sign change $(-1)^{k}$, $k$ the number of up spins on one
sublattice, the heat kernel is a limit of products of the gates $I + c\,|\psi\rangle\langle\psi|$,
$\psi = |10\rangle + |01\rangle$, $c > 0$, one per bond, whose symbols
$(x+u)(y+v) + c(x+y)(u+v)$ are stable; stability passes to products and limits; the stable
quadratic in two free spins gives
$`0 \le d_A d_{A'} - b^2 \le 2\sqrt{d_B d_I d_A d_{A'}}`$ for the kernel entries of two configurations
$A, A'$ that differ by one exchange; and Perron–Frobenius in each sector together with a nonzero
two-by-two minor of the two lowest vectors of the sector zero gives
$\epsilon_{0,2} \ge (\epsilon_{-1} + \epsilon_1)/2 = \epsilon_1$. The gates of a leg bond and of a
rung bond differ only in the constant $c$ ($J_\perp$ times the time step for a rung), and the graph
of exchanges on the ladder ring is connected.

**Momentum.** Let $T$ translate the ladder by one rung, and let $\Sigma = (-1)^k$ be the sign
change, $k$ the number of up spins on one sublattice. $T$ exchanges the sublattices, so
$T \Sigma T^{-1} = (-1)^{K} \Sigma$ with $K$ the total number of up spins, which is $n + 1$ in the
sector $S^z_{\mathrm{tot}} = 1$ of the ring of $n$ rungs. The signed Hamiltonian
$\Sigma H \Sigma$ has nonpositive off-diagonal entries and is irreducible in that sector, so its
lowest vector there is unique and positive; $T$ permutes the configurations and commutes with
$\Sigma H \Sigma$ on the sector, so it fixes that vector. Undoing the sign, the lowest state of the
sector has $T = (-1)^{n+1} = -1$ for even $n$: momentum $\pi$. Translations commute with the spin
rotations, so its whole multiplet has momentum $\pi$, and three of its states are the three
entries at the gap reserved in Lemma 2.

This section is the one input that is neither computed nor formalized here. The note is a
working note, and the argument was written out and checked by hand for the spin-1 ring in the
spin-1 method, not separately for the ladder beyond the remarks above. `test/runtests.jl`
diagonalizes the rings of four and six rungs at both couplings in floating point and finds a
singlet ground state with momentum zero and a threefold first excited level with momentum $\pi$;
this illustrates the statement and proves nothing for longer rings.

## 7. Momentum trials

The trial states are those of Section 7 of the spin-1 method, for a cell with four states. The
file `results/magnon_<id>.json` holds real matrices $A^s, B^s$ of size 24 or 16 ($s$ runs over the
four states of a rung in the physical $S^z$ basis, with charges $m_s = 1, 0, 0, -1$) and integer
virtual charges $q_i$. `Momenta.read_trial` checks on every entry that

```math
A^s_{ij} = 0 \ \text{unless}\ m_s = q_i - q_j, \qquad B^s_{ij} = 0 \ \text{unless}\ m_s = q_i - q_j + 1 .
```

Let $|j\rangle$ be the periodic matrix-product state with $B$ at rung $j$ and $A$ elsewhere. Its
amplitudes are traces of ordered products, so by telescoping every nonzero amplitude has total
magnetization one, and $T|j\rangle = |j+1\rangle$. For $k = \pi + 2\pi l/n$ with $0 < l < n/2$ the
state $\sum_j e^{-ikj}|j\rangle$ has momentum $k$. Its squared norm and its expectation of
$H_n + ns$, each divided by $n$, are

```math
\sum_{d=0}^{n/2} (2 - \delta_{d0} - \delta_{d,n/2}) \cos(kd)\, \langle 0|O|d\rangle, \qquad O = 1,\ H_n + ns ,
```

by translation invariance, reality, and the symmetry $d \to n - d$. `Momenta.correlations`
encloses the numbers $\langle 0|O|d\rangle$ and `Momenta.rayleigh` requires a positive lower
endpoint for the norm and returns an enclosure of the quotient; $\bar u_l$ is its upper endpoint.
So the sector of magnetization one and momentum $k$ contains an eigenvalue $E$ with
$E + ns \le \bar u_l$. In a basis of simultaneous eigenvectors of the energy, the total spin, the
magnetization and the translation, this state lies in a multiplet of spin at least one, which has
three states at momentum $k$; complex conjugation (the Hamiltonian and $T$ are real in the $S^z$
basis) gives three states at $-k$. For $0 < l < n/2$ the momenta $\pm k$ are distinct, differ
from $\pi$, and differ for different $l$. Hence each $l$ gives six eigenstates, different from the
ground state (a singlet) and from the triplet at momentum $\pi$ reserved at the gap, with weights
at least $e^{-t_0 \bar u_l}$ in the normalization with the shift $s$.

At $J_\perp = 1$ the certificate uses $1 \le l \le \lceil n/10 \rceil$ at the 30 grid lengths in
$[40, 420]$ (42 to 390 rungs); at $J_\perp = 2$, $1 \le l \le \lceil n/4 \rceil$ at the grid lengths in
$[20, 420]$ (20 to 390 rungs). In both cases $\lceil n/\mathrm{per} \rceil < n/2$ is checked.

**Contractions.** The overlaps and the matrix elements are sums of traces of products of the
double-layer transfer matrices $T_X = \sum_s U^s \otimes V^s$ and bond insertions
$K_{XY} = \sum (h + s)_{ab,cd}\, U^a W^b \otimes V^c D^d$ for the pairs of tensors
$(A,A), (B,A), (A,B), (B,B)$, by the recursions of the spin-1 method (its Section 7, "Finite
contractions"), which `Momenta.segment`, `marked`, `diagonal!` and `join!` implement unchanged. The
two-cell term $h$ contains the leg bonds and half of the rung term of either rung, so the sum over
the bonds of the ring is $H_n$. The difference of the two virtual charges is conserved by the
transfer matrices of $(A,A)$ and $(B,B)$ and changes by $\pm 1$ across the mixed ones, and the
contractions are done block by block.

**Arithmetic.** The tensor entries are integers in units of $2^{-30}$, exact in binary64. The
entries of $T$ and $K$ are evaluated in interval arithmetic; each block is then a binary64 center
with a Frobenius radius, and products of blocks use the ball product of `TrialEnergy` (for
centers of norm at most $p, q$ and radii $u, v$: $pv + uq + uv$ plus $\gamma_{k+2}\,pq$ and an
underflow term for inner dimension $k$). Sums of balls add $\gamma_1$ times the norms. The search
for the tensors (`scripts/magnon.jl`) is floating point and is not trusted.

## 8. Arithmetic

- **Exact:** the reflection-positivity identities, the filters and caps, the grid, the stored rates,
  the defects, and the rational chain.
- **Interval arithmetic (`BigFloat` endpoints):** the base row, every step of the comparison, the
  strict comparisons, the seed excess, the interpolation, and the tests of the short rings.
- **IEEE binary64 with a priori rounding bounds:** the spectra (as in the lifted seed) and the
  ball products of the trial transfer matrices.
- **Witnesses, not trusted:** the two lists of rates, the predecessors, the trial tensor, the
  Lanczos vectors. `scripts/scan.jl` is a floating-point diagnostic.
