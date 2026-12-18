# Method: lifted seeds for the dimerized chain

The method is that of [`code/models/blbq_lifted_seed/METHOD.md`](../blbq_lifted_seed/METHOD.md), called
the reference below. One step of it has to be proved again, because the dimerized chain is reflection
positive only with an internal reflection of its two-spin cell: the sector decomposition of the twisted
traces (Section 1). Sections 2 to 4 list the other steps and say what changes for a cell with four states.
Lengths count cells; all rings have an even number of cells.

## 1. Twisted traces and their sectors

A cell consists of the spins $a$ (left) and $b$ (right) joined by the strong bond. Let $U_g$ be the
rotation $g \in \mathrm{SO}(3)$ of both spins of one cell (a cell carries the spins $0 \oplus 1$, so this is a
representation of $\mathrm{SO}(3)$). The twisted ring $H_n(g)$ is $H_n$ with the weak bond between cell $n$
and cell $1$ conjugated by $U_g$ on cell $1$. With a shift $\kappa$ per cell,

```math
Z(n, g; \beta) = e^{-\beta\kappa n}\,\mathrm{Tr}\,e^{-\beta H_n(g)}, \qquad
g \in \{1,\ P = R_z(\pi),\ C = R_z(2\pi/3)\}.
```

**Proposition 1.** *Let $0 \le \delta < 1$. For every $\beta \ge 0$, every finite set $\mathcal N$ of positive
even lengths, and every $\eta > 0$ there are finitely many numbers $\lambda \ge 0$, each in one of three
classes $I, O, N$, such that for all $n \in \mathcal N$, with $S_n = \sum_{\lambda \in S} \lambda^n$,*

```math
\bigl|Z(n,1) - (I_n + 2 O_n + 3 N_n)\bigr| \le \eta, \quad
\bigl|Z(n,P) - (I_n + 2 O_n - N_n)\bigr| \le \eta, \quad
\bigl|Z(n,C) - (I_n - O_n)\bigr| \le \eta .
```

This is the statement that the Lean theorem `CertifiedGaps.LiftedSeed.purities` assumes as
`SectorApprox SectorScheme.ion`, at the two inverse temperatures $\beta_0$ and $\beta$ of the seed and at the
even lengths that the seed uses. The Lean hypothesis is stated for the traces without the factor
$e^{-\beta\kappa n}$; the two forms are equivalent (`SectorApprox.scale`, the numbers $\lambda$ are rescaled by
$e^{\beta\kappa}$). The Lean library proves the hypothesis for rings without an internal reflection and with
real label symmetries (`A4Symmetry.sectorApprox_ion`); the dimerized chain needs the internal reflection
$F$, so we give the proof. The theorem `purities` is not instantiated for this model in Lean.

*Proof.* **Frame.** Write $X = S^x$, $A = iS^y$, $Z = S^z$ for the real spin matrices and
$P_1, P_2, P_3 = X, A, Z$. Rotate the right spin of every cell by $e^{i\pi S^y} = 2A$ as in `verify_rp`.
In this frame the cell term $o$ is real and symmetric, the swap $F$ of the two spins of a cell satisfies
$F o F = o$, and the weak bond between the cells $j$ and $j + 1$ is

```math
-h_{j,j+1} = (1 - \delta) \sum_{\alpha=1}^{3} C_\alpha \otimes C'_\alpha, \qquad
C_\alpha = 1 \otimes P_\alpha, \quad C'_\alpha = F C_\alpha F = P_\alpha \otimes 1 .
```

A rotation $g$ with the spin-1/2 matrix $u_g$ acts on a cell as $W_g = u_g \otimes \overline{u_g}$, because
$(2A)\,u\,(2A)^{-1} = \overline u$ for every $u \in \mathrm{SU}(2)$. Let $y = R_y(\pi)$ and $g' = y g y^{-1}$;
then $u_{g'} = \pm\overline{u_g}$ and $F W_g F = \overline{u_g} \otimes u_g = W_{g'} = \overline{W_g}$. Define the
matrix $m(g)$ by $\overline{u_g}\, P_\alpha\, \overline{u_g}^{\,\dagger} = \sum_\beta m_{\alpha\beta}(g) P_\beta$. Since
$\mathrm{tr}(P_\alpha^\dagger P_\beta) = \tfrac12 \delta_{\alpha\beta}$, the matrix $m(g)$ is unitary. Taking
complex conjugates (the $P_\alpha$ are real) gives $u_g P_\alpha u_g^\dagger = \sum_\beta \overline{m_{\alpha\beta}(g)} P_\beta$.
Hence

```math
W_g C_\alpha W_g^\dagger = \sum_\beta m_{\alpha\beta}(g)\, C_\beta, \qquad
W_g C'_\alpha W_g^\dagger = \sum_\beta \overline{m_{\alpha\beta}(g)}\, C'_\beta, \qquad m(g') = \overline{m(g)} .
```

With this convention $m(gh) = m(h)\,m(g)$, so $g \mapsto m(g^{-1})$ is a representation of
$\mathrm{SO}(3)$ (spin 1). Now conjugate every odd cell by $F$. This is a unitary map of the ring that
leaves all cell terms unchanged. Because $n$ is even, every bond, including the closing bond $(n, 1)$,
joins an even and an odd cell. A bond from an even cell to the odd cell on its right becomes
$(1 - \delta) \sum_\alpha C_\alpha \otimes C_\alpha$, and a bond from an odd cell to the even cell on its right
becomes $(1 - \delta) \sum_\alpha C'_\alpha \otimes C'_\alpha$. So every cell, even or odd, meets the bond on one of
its sides through the matrices $C_\alpha$ and the bond on its other side through the matrices $C'_\alpha$:
an even cell has $C'$ on its left and $C$ on its right, an odd cell has $C$ on its left and $C'$ on its
right. The rotation $g$ acts on even cells as $W_g$ and on odd cells as $F W_g F = W_{g'}$.

**Trotter kernel.** Let $\nu$ be the number of time slices. Put $\tau = \beta/\nu$, $E = e^{-\tau o}$,
$C_0 = C'_0 = 1$, and the weights $w_0 = 1$, $w_\alpha = \tau (1 - \delta) \ge 0$. Let $B_j = 1 - \tau h_{j,j+1}$ be the
bond factor of the bond $(j, j+1)$ in the frame above, $B_j = \sum_{a=0}^{3} w_a\, C_a \otimes C_a$ for even $j$ and
$B_j = \sum_{a=0}^{3} w_a\, C'_a \otimes C'_a$ for odd $j$, and

```math
T_\nu = \Bigl(\prod_j E_j^{1/2}\Bigr) \Bigl(\prod_{j\ \mathrm{odd}} B_j\Bigr)
      \Bigl(\prod_{j\ \mathrm{even}} B_j\Bigr) \Bigl(\prod_j E_j^{1/2}\Bigr) .
```

The factors in each product commute, $T_\nu = 1 - \tau H' + O(\tau^2)$ for the Hamiltonian $H'$ in this frame,
and so $\mathrm{Tr}\,T_\nu^\nu \to \mathrm{Tr}\,e^{-\beta H'} = \mathrm{Tr}\,e^{-\beta H_n}$ as $\nu \to \infty$. Expanding every $B_j$ in
every time slice labels each bond by a word in $\{0, 1, 2, 3\}^\nu$. The trace factorizes over the cells.
In every slice the even bonds act first (they are the right factor of $T_\nu$), which is why $C'$ stands
to the left of $C$ in the kernel below. At an even cell the bond to its right is even and enters through
$C$, the bond to its left is odd and enters through $C'$; at an odd cell the bond to its left is even and
enters through $C$, the bond to its right is odd and enters through $C'$. So with

```math
K(a, b) = \prod_{t} \sqrt{w_{a_t} w_{b_t}}\;\,
\mathrm{tr}\Bigl(\prod_{t=1}^{\nu} E^{1/2}\, C'_{a_t} C_{b_t}\, E^{1/2}\Bigr)
```

(ordered in $t$) an even cell between the bond words $a$ (left) and $b$ (right) contributes $K(a, b)$, and
an odd cell between the bond words $b$ (left) and $c$ (right) contributes $K(c, b)$. The matrix $K$ is real,
because $C_a$, $C'_a$, and $E$ are real. Hence $\mathrm{Tr}\,T_\nu^\nu = \mathrm{Tr}\,(K^{\mathsf T} K)^{n/2}$ with the
positive semidefinite matrix $\Pi = K^{\mathsf T} K$.

**Symmetry.** Let $M(g)$ act on bond words by $m(g) \oplus 1$ in every slice (the label 0 is fixed). It is
unitary, $\rho(g) = M(g^{-1})$ is a representation of $\mathrm{SO}(3)$ on $\mathbb C^{4^\nu}$, and the weights
do not depend on the labels $1, 2, 3$. Because $W_g$ commutes with $E$, inserting $W_g^\dagger W_g$ between all
factors of the trace gives $K = \overline{M(g)}\, K\, M(g)^{\mathsf T}$. Since $M(g)$ is unitary,
$M(g)^{\mathsf T} = \overline{M(g)}^{\,-1}$, so $K$ commutes with $\overline{M(g)} = M(g')$ for every $g$, that is with
the whole representation $\rho$. Then $K^{\mathsf T} = K^\dagger$ commutes with $\rho$ as well, because $\rho$ is
unitary, and so does $\Pi$.

**Twist.** In the frame above the closing bond $(n, 1)$ joins the even cell $n$ to the odd cell $1$, on
which $U_g$ has become $W_{g'}$. The twist therefore replaces this bond by
$(1 - \delta) \sum_{\alpha\beta} m_{\alpha\beta}(g')\, C_\alpha \otimes C_\beta$, which couples the word at the left end
of the bond to the word at its right end by the matrix $M(g')$ (the label 0 is fixed and the weights
of the labels $1, 2, 3$ are equal, so the weights are not affected). So the Trotter approximation of the
twisted trace is $\mathrm{Tr}\bigl(\Pi^{n/2} M(g')\bigr)$, and it converges to $\mathrm{Tr}\,e^{-\beta H_n(g)}$ for the
same reason as before. For $g \ne 1$ the matrix $M(g')$ is complex; the trace is real by the character
formula below.

**Sectors.** Decompose $\mathbb C^{4^\nu}$ into isotypic components of $\rho$, and let $\mu \ge 0$ run
over the eigenvalues of $\Pi$ on the multiplicity space of spin $J$. Then
$\mathrm{Tr}(\Pi^{n/2} M(g')) = \sum_J \chi_J(g) \sum_\mu \mu^{n/2}$, because $M(g') = \rho(g'^{-1})$, characters are
class functions, $g'$ is conjugate to $g$, and $\chi_J(g^{-1}) = \chi_J(g)$. Restricted to the tetrahedral group
generated by $P$ and the rotation by $2\pi/3$ about the axis $(1, 1, 1)$, whose elements of order 3 are all
conjugate to $C$ in $\mathrm{SO}(3)$, spin $J$ splits into the irreducible representations of
dimensions $1, 1, 1, 3$. The two complex one-dimensional ones occur equally often, because $\chi_J$ is real,
and are counted together as $O$. Take $\lambda = e^{-\beta\kappa} \sqrt\mu$ once for every copy of the trivial representation ($I$),
of the complex pair ($O$), and of the three-dimensional one ($N$) in spin $J$. The characters of the
three classes at $1, P, C$ are $(1, 1, 1)$, $(2, 2, -1)$, $(3, -1, 0)$, which gives the three formulas at
finite $\nu$ exactly. Choosing $\nu$ large enough for the finitely many lengths in $\mathcal N$ proves the
claim. $\square$

On the ring of two cells the two bonds between the cells are distinct (one even, one odd, and the even
one carries the twist); the certificates do not use this ring. Only even lengths occur in the seed: the
table lengths $4, 6, \dots$, the half length $k = qr$ with $q$ even, and $2k$, $4k$. The traces depend on
the twist only through its conjugacy class, so the choice of the $z$ axis for the spectra is immaterial.
The test set "sector moments are nonnegative" checks the signs and the log-convexity of $I_n, O_n, N_n$
on the complete rings, and the test set of every stored certificate checks them on the stored table.

## 2. Levels of the twisted rings

`src/TwistedRings.jl` is the module of the reference for a cell with $d$ states and integer charges: the
physical $S^z$ basis of a cell, charges $1, 0, 0, -1$, and the two-cell term

```math
b_{j,j+1} = (1 - \delta)\, \mathbf S_{b,j} \cdot \mathbf S_{a,j+1}
          + \tfrac{1 + \delta}{2}\,\bigl(\mathbf S_{a,j} \cdot \mathbf S_{b,j} + \mathbf S_{a,j+1} \cdot \mathbf S_{b,j+1}\bigr),
```

whose sum over the ring is $H_n$. `Cell` checks over the rationals that this term conserves the charge
and commutes with the spin flip; these two properties are all that the block structure uses (uniform
gauge of the twist, momentum blocks, and the classes of blocks with equal spectra).

- **4, 6 cells:** complete spectra by `VerifiedSpectra.verified_eigen`, recomputed by every check.
- **8 cells:** complete as well ($4^8$ states, blocks of dimension up to 1620). The enclosed spectrum
  is stored, and `read_levels` checks that the stored blocks are distinct and add up to $4^8$ states.
  `check.jl --full` recomputes it.
- **10 cells (and 12, where a point uses them):** a few low levels per block with $|S^z| \le 4$ and
  $\le 3$, enclosed by Lemma 1 of the reference (`enclose_levels`).

## 3. The missed levels, the caps, and the lift

Lemmas 2 and 3 of the reference bound the weight of the levels that are not listed, from the sector
moments of the shorter rings at a small inverse temperature $\beta'$; they use only Proposition 1 and
the positivity of the Boltzmann weights of $H_n(g)$. `src/TraceTable.jl` and `src/LiftedSeed.jl` are
unchanged copies of the reference, and `check_seed` evaluates the conditions of the Lean predicate
`LiftedSeed.Valid` in exact rational arithmetic.

## 4. The trial state

`src/TrialEnergy.jl` bounds the energy of a uniform matrix-product state with real
$\chi \times 4 \times \chi$ tensors (one tensor per cell) on the ring of $4k$ cells, with the two-cell term
$b$ above. The constants of the rounding analysis that depended on the three states of a spin-1 site
in the reference depend on $d = 4$ here.
