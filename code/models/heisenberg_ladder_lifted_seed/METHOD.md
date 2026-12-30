# Method: lifted seeds for the ladder

This document proves the one step that is new compared with
[`code/models/blbq_lifted_seed/METHOD.md`](../blbq_lifted_seed/METHOD.md): the sector decomposition of
the twisted traces of the ladder (Section 1). Sections 2 to 4 list the other steps and say what changes
for a cell with four states. Lengths count rungs; all rings have an even number of rungs.

## 1. Twisted traces and their sectors

Let $U_g$ be the rotation $g \in \mathrm{SO}(3)$ of both spins of one rung (a rung carries the spins
$0 \oplus 1$, so this is a representation of $\mathrm{SO}(3)$). The twisted ring $H_n(g)$ is $H_n$ with the
two leg bonds between rung $n$ and rung $1$ conjugated by $U_g$ on rung $1$. With a shift $\kappa$ per rung,

```math
Z(n, g; \beta) = e^{-\beta\kappa n}\,\mathrm{Tr}\,e^{-\beta H_n(g)}, \qquad
g \in \{1,\ P = R_z(\pi),\ C = R_z(2\pi/3)\}.
```

**Proposition 1.** *For every $\beta \ge 0$, every finite set $\mathcal N$ of positive even lengths, and every
$\delta > 0$ there are finitely many numbers $\lambda \ge 0$, each in one of three classes $I, O, N$, such
that for all $n \in \mathcal N$, with $S_n = \sum_{\lambda \in S} \lambda^n$,*

```math
\bigl|Z(n,1) - (I_n + 2 O_n + 3 N_n)\bigr| \le \delta, \quad
\bigl|Z(n,P) - (I_n + 2 O_n - N_n)\bigr| \le \delta, \quad
\bigl|Z(n,C) - (I_n - O_n)\bigr| \le \delta .
```

This is the statement that the Lean theorem `CertifiedGaps.LiftedSeed.purities` assumes as
`SectorApprox SectorScheme.ion`, at the two inverse temperatures $\beta_0$ and $\beta$ of the seed and at the
even lengths that the seed uses. The Lean hypothesis is stated for the traces without the factor
$e^{-\beta\kappa n}$; the two forms are equivalent (`SectorApprox.scale`, the numbers $\lambda$ are rescaled by
$e^{\beta\kappa}$). The Lean library proves the hypothesis for rings without an internal reflection and with
real label symmetries (`A4Symmetry.sectorApprox_ion`); the ladder needs the internal reflection $F$, so we
give the proof. The theorem `purities` is not instantiated for the ladder in Lean: the Lean records of this
model take the two seed defects as hypotheses.

*Proof.* **Frame.** Rotate the leg-2 spin of every rung by $u = e^{i\pi S^y}$ as in `verify_rp`, and
then conjugate every odd rung by $F = \sigma^y \otimes \sigma^y$. For even $n$ this is a unitary map of the
ring. Since $-h = \sum_\alpha C_\alpha \otimes F C_\alpha F$ with six real matrices $C_\alpha$ and $F^2 = 1$,
every bond becomes $-h' = \sum_\alpha C_\alpha \otimes C_\alpha$, and the on-site term $o = F o F$ is
unchanged, real, and symmetric. In this frame the rotation $g$ acts on even rungs as $W_g$ (the rotated
$U_g$) and on odd rungs as $F W_g F$. Now $-F$ is the rotation $y = R_y(\pi)$ in the rotated frame, so
$F W_g F = W_{g'}$ with $g' = y g y^{-1}$. The six matrices $C_\alpha$ span the two spin vectors of the
rung: $W_g C_\alpha W_g^\dagger = \sum_\beta m_{\alpha\beta}(g)\, C_\beta$ with a unitary matrix $m(g)$. With
this convention $m(gh) = m(h)\,m(g)$, so $g \mapsto m(g^{-1})$ is a representation of $\mathrm{SO}(3)$ (two
copies of spin 1). The bond is invariant under $W_g \otimes W_{g'}$,
that is $m(g)^{\mathsf T} m(g') = 1$, so $m(g') = \overline{m(g)}$.

**Trotter kernel.** Let $\nu$ be the number of time slices. Put $\tau = \beta/\nu$, $E = e^{-\tau o}$, $C_0 = 1$, and the weights $w_0 = 1$,
$w_\alpha = \tau$. Let $B_{j} = \sum_{a=0}^{6} w_a\, C_a \otimes C_a = 1 - \tau h'_{j,j+1}$ on the bond
$(j, j+1)$, and

```math
T_\nu = \Bigl(\prod_j E_j^{1/2}\Bigr) \Bigl(\prod_{j\ \mathrm{odd}} B_j\Bigr)
      \Bigl(\prod_{j\ \mathrm{even}} B_j\Bigr) \Bigl(\prod_j E_j^{1/2}\Bigr) .
```

The factors in each product commute, $T_\nu = 1 - \tau H' + O(\tau^2)$, and so
$\mathrm{Tr}\,T_\nu^\nu \to \mathrm{Tr}\,e^{-\beta H'}$ as $\nu \to \infty$. Expanding every $B_j$ in every time slice
labels each bond by a word $a \in \{0, \dots, 6\}^\nu$. The trace factorizes over the rungs. At an even rung
the bond to its right acts first (it is an even bond), at an odd rung the bond to its left, so with

```math
K(a, b) = \prod_{t} \sqrt{w_{a_t} w_{b_t}}\;\,
\mathrm{tr}\Bigl(\prod_{t=1}^{\nu} E^{1/2}\, C_{a_t} C_{b_t}\, E^{1/2}\Bigr)
```

(ordered in $t$) an even rung between the bond words $a$ (left) and $b$ (right) contributes $K(a, b)$, and
an odd rung contributes $K(b, a)$. The matrix $K$ is real, hence
$\mathrm{Tr}\,T_\nu^\nu = \mathrm{Tr}\,(K^{\mathsf T} K)^{n/2}$ with the positive semidefinite matrix
$\Pi = K^{\mathsf T} K$.

**Symmetry.** Let $M(g)$ act on bond words by $m(g) \oplus 1$ in every slice (the label 0 is fixed). It is
unitary, $\rho(g) = M(g^{-1})$ is a representation of $\mathrm{SO}(3)$ on $\mathbb C^{7^\nu}$, and $M(g)$
leaves the weights invariant.
Because $W_g$ commutes with $E$, inserting $W_g^\dagger W_g$ between all factors of the trace gives
$K = M(g)\, K\, M(g)^{\mathsf T}$, that is $K\,\overline{M(g)} = M(g)\,K$, and $\overline{M(g)} = M(g')$.
Taking adjoints, $K^{\mathsf T} M(g) = M(g') K^{\mathsf T}$. Hence $\Pi$ commutes with $M(g')$ for all $g$,
that is with the whole representation $\rho$.

**Twist.** The twist replaces the closing bond by $\sum_{\alpha\beta} m_{\alpha\beta}(\tilde g)\,
C_\alpha \otimes C_\beta$ with $\tilde g \in \{g, g'\}$, which inserts $M(\tilde g)$ or its transpose once
into the cyclic product. So the Trotter approximation of the twisted trace is
$\mathrm{Tr}\bigl(\Pi^{n/2} M(\hat g)\bigr)$ with $\hat g$ conjugate to $g$ or $g^{-1}$, and it converges
to $\mathrm{Tr}\,e^{-\beta H_n(g)}$ for the same reason as before.

**Sectors.** Decompose $\mathbb C^{7^\nu}$ into isotypic components of $\rho$, and let $\mu \ge 0$ run
over the eigenvalues of $\Pi$ on the multiplicity space of spin $J$. Then
$\mathrm{Tr}(\Pi^{n/2} M(\hat g)) = \sum_J \chi_J(g) \sum_\mu \mu^{n/2}$, because $M(\hat g) = \rho(\hat g^{-1})$, characters
are class functions, and $\chi_J(g^{-1}) = \chi_J(g)$. Restricted to the tetrahedral group generated by $P$ and the
rotation by $2\pi/3$ about the axis $(1, 1, 1)$, whose elements of order 3 are all conjugate to $C$ in
$\mathrm{SO}(3)$, spin $J$ splits into the irreducible representations of dimensions $1, 1, 1, 3$. The
two complex one-dimensional ones occur equally often, because $\chi_J$ is real, and are counted together
as $O$. Take
$\lambda = e^{-\beta\kappa} \sqrt\mu$ once for every copy of the trivial representation ($I$), of the
complex pair ($O$), and of the three-dimensional one ($N$) in spin $J$. The characters of the three
classes at $1, P, C$ are $(1, 1, 1)$, $(2, 2, -1)$, $(3, -1, 0)$, which gives the three formulas at finite $\nu$ exactly. Choosing $\nu$ large enough for the
finitely many lengths in $\mathcal N$ proves the claim. $\square$

On the ring of two rungs the two bonds between the rungs are distinct (one even, one odd, and the even
one carries the twist); the certificates do not use this ring. Only even lengths occur in the seed: the table lengths $4, 6, \dots, 12$, the half length $k = qr$ with
$q$ even, and $2k$, $4k$. The traces depend on the twist only through its conjugacy class, so the choice
of the $z$ axis for the spectra is immaterial. The test set "sector moments are nonnegative" checks the
signs of $I_n, O_n, N_n$ on the complete rings.

## 2. Levels of the twisted rings

`src/TwistedRings.jl` is the module of `blbq_lifted_seed` for a cell with $d$ states and integer
charges: the physical $S^z$ basis of a rung, charges $1, 0, 0, -1$, and the two-cell term

```math
b_{j,j+1} = \mathbf S_{1,j} \cdot \mathbf S_{1,j+1} + \mathbf S_{2,j} \cdot \mathbf S_{2,j+1}
          + \tfrac{J_\perp}{2}\,\bigl(\mathbf S_{1,j} \cdot \mathbf S_{2,j} + \mathbf S_{1,j+1} \cdot \mathbf S_{2,j+1}\bigr),
```

whose sum over the ring is $H_n$. `Cell` checks over the rationals that this term conserves the charge
and commutes with the spin flip; these two properties are all that the block structure uses (uniform
gauge of the twist, momentum blocks, and the classes of blocks with equal spectra).

- **4, 6 rungs:** complete spectra by `VerifiedSpectra.verified_eigen`, recomputed by every check.
- **8 rungs:** complete as well ($4^8$ states, blocks of dimension up to 1620). The enclosed spectrum
  is stored, and `read_levels` checks that the stored blocks are distinct and add up to $4^8$ states.
  `check.jl --full` recomputes it.
- **10, 12 rungs:** a few low levels per block with $|S^z| \le 4$ and $\le 3$, enclosed by Lemma 1 of
  the reference (`enclose_levels`).

## 3. The missed levels, the caps, and the lift

Lemmas 2 and 3 of the reference bound the weight of the levels that are not listed, from the sector
moments of the shorter rings at a small inverse temperature $\beta'$; they use only Proposition 1 and
the positivity of the Boltzmann weights of $H_n(g)$. `src/TraceTable.jl` and `src/LiftedSeed.jl` are
unchanged copies of the reference, and `check_seed` evaluates the conditions of the Lean predicate
`LiftedSeed.Valid` in exact rational arithmetic.

## 4. The trial state

`src/TrialEnergy.jl` bounds the energy of a uniform matrix-product state with real
$\chi \times 4 \times \chi$ tensors on the ring of $4k$ rungs, with the two-cell term $b$ above. The
constants of the rounding analysis that depended on the three states of a spin-1 site now depend
on $d = 4$.
