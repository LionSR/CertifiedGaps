# Projected trace bounds for the spin-2 Heisenberg chain

Use the [projected trace](../spin2/METHOD.md#paper-v-projected-trace) with
unit exchange. A length step uses auxiliary heat traces. A thermal step
uses periodic matrix product states. Both use a variance estimate on
a singlet together with lower bounds on charged spectral weights. The
initial ceiling comes from diagonalization on at most eight sites.

## Reading the certificate

The [checker](src/ProjectedGap.jl) follows three steps.

1. Start with the [short projected moments](#short-projected-moments-at-inverse-temperature-three)
   and alternate changes of inverse temperature with changes of length.
   The [coupled bound](#keeping-the-mass-required-by-the-variance-estimate)
   applies in both directions. The [path](README.md#finite-calculation)
   ends at length 256. The shift in all those comparisons is $\kappa=4.761248$.
2. The [local bulk trial](#a-local-trial-for-the-bulk-energy) justifies
   the change of shift. Use the
   [two power sums and spectral weights](#relating-the-hypotheses-to-the-periodic-hamiltonian)
   to interpret the resulting bounds on the periodic ring. These are the
   ingredients needed by the earlier conditional theorem.
3. For the new bound follow
   [the separate continuation](#from-projected-traces-to-an-ordinary-seed).
   It uses the two power sums at different scales and converts the projected
   bounds into ordinary partition function enclosures. The standard
   spacetime bootstrap handles the large rings. Shorter lengths use a
   four-site estimate of the twist cost.

### Input tables

The [thermal trials](#thermal-trial-functions) give the following singlet
energy intervals and variance ceilings at shift $\kappa$. The other
three columns are upper energy bounds. The twisted labels are $n+1$
and $1$ through 80 sites, then $n+1$ and $n+3$, up to conjugation
modulo $2n$. No quintet is required on the two longest rings.

| Sites | Singlet energy | Variance | Quintet | Twist 1 | Twist 2 |
|---:|:---|---:|---:|---:|---:|
| 16 | [−0.19588965, −0.19588962] | 0.00018122 | 0.73204582 | 0.89098195 | 1.13796608 |
| 24 | [−0.11974208, −0.11974204] | 0.00162070 | 0.56038744 | 0.59490583 | 0.81909948 |
| 36 | [−0.06993220, −0.06993216] | 0.00045099 | 0.44215371 | 0.41357559 | 0.64144361 |
| 54 | [−0.0375736, −0.0375734] | 0.0002138 | 0.3659748 | 0.2670761 | 0.4400538 |
| 80 | [−0.017932, −0.017930] | 0.000111 | 0.3390252 | 0.1922734 | 0.3717616 |
| 160 | [−0.002564, −0.002562] | 0.0000195 | — | 0.125428 | 0.276819 |
| 256 | [−0.0003381, −0.0003378] | 0.0000291 | — | 0.107246 | 0.189034 |

These are the spatial inputs **before** conversion from $c=4.7612463$
to $\kappa$. The last three columns are lower bounds on the quintet
quotient and the moduli of the negative and positive twisted quotients.
At 15 and 22 the singlet trial includes
[one power iteration](#verifying-the-spatial-trial-after-one-power-iteration).
At 32 only the negative probe is needed.

| $\beta$ | Singlet quotient | Variance | Quintet | Negative | Positive |
|---:|:---|---:|---:|---:|---:|
| 5 | [1.03053159, 1.03053162] | 0.00000852 | 0.87580536 | 0.86486197 | 0.81725014 |
| 7 | [1.01971655, 1.01971658] | 0.00000609 | 0.89865873 | 0.90164971 | 0.86003049 |
| 10 | [1.01180032, 1.01180035] | 0.00002131 | 0.91676195 | 0.92964356 | 0.89103071 |
| 15 | [1.00595646, 1.00595668] | 0.00000378 | 0.93177822 | 0.95065600 | 0.91163547 |
| 22 | [1.00263674, 1.00263680] | 0.00000345 | 0.94076591 | 0.96273674 | 0.92145058 |
| 32 | — | — | — | 0.970242 | — |

## Which finite matrices are needed for a length step?

Take an auxiliary rotation representation $V$, a scalar $Q$ and a vector of
Hermitian operators $C$ on $V$. We use real reduced matrix elements, with the
adjoint symmetry of the angular code in
[spatial.jl](../spin2/scripts/paper_v/transfer/spatial.jl).
The auxiliary Hamiltonians are

```math
\begin{aligned}
H_0 &= Q_L+Q_R+C_L\cdot C_R,\\
H_1 &= Q_L+Q_R+C_L\cdot S_1+S_1\cdot C_R,\\
H_2 &= Q_L+Q_R+C_L\cdot S_1+S_1\cdot S_2+S_2\cdot C_R .
\end{aligned}
```

Here the subscripts on the auxiliary operators denote the two ends. With the
same shift $c=4.7612463$ as the spatial calculation of Paper V, put

```math
M_k=e^{-ck\beta}\,\mathrm{Tr}\,e^{-\beta H_k},\qquad
y=M_1/M_0,\qquad v=M_2/M_0-y^2 .
```

One interpretation uses histories consisting of an ordered list of times in
$[0,\beta]$ and a Cartesian label at each time. Use counting measure on the
labels and Lebesgue measure on each ordered simplex, including the empty
history with mass one. At an auxiliary site take the trace of the ordered
product of $iC^a$ at events and $e^{-tQ}$ during free intervals. A bulk
site takes a history on each side, merges the events and uses $iS^a$, with
an overall factor $e^{-c\beta}$. In bases where time reversal acts by
conjugation these are real functions, since it fixes $Q$ and negates each
component of $C$ and $S$. The bulk kernel is symmetric in its two histories.
All contractions are absolutely convergent by bounding each operator by
its norm and using the simplex volumes $\beta^m/m!$.

Connecting two ends through $k$ kernels gives the Duhamel expansion of
$M_k$. Every paired event inserts the negative of a bond, including the
direct auxiliary interaction for $k=0$. Thus $y$ and $v$ give the Rayleigh
quotient and variance of the bulk kernel on the boundary function. In
particular, the physical ground state need not be well approximated by a
matrix product state for these identities to hold.

## Choice of auxiliary parameters

Use the right-canonical tensor $A$ of the
[dimension-295 trial](../spin2/results/trial-295-symmetric-certificate.json).
Write $Y$ for its unital channel and $\rho$ for a stationary density of the
adjoint. Compress the end spin and first bond through one and two copies of
the isometry respectively. Calling the second compression $B$, solve

```math
(I-Y)Q = B-\mathrm{Tr}(\rho B) I,\qquad \mathrm{Tr}(\rho Q)=0.
```

Truncate in complete spin multiplets, prioritizing the largest eigenvalues
of $\rho$, then diagonalize the truncated $Q$ within each spin. The stored
sign convention is $q=-Q$. A common scalar offset in $q$ cancels in $y,v$.

For a real parameter vector $x$ of independent entries, write $f_x$ for
its boundary function. Optimize $-\log(y)/\beta$ with BFGS. To initialize
the inverse Hessian, evaluate the mixed second derivative

```math
G_{ij}=\left.\frac{1}{\beta}
\frac{\partial^2}{\partial x_i\partial x'_j}
\log\langle f_x,f_{x'}\rangle\right|_{x'=x}.
```

It is the Gram matrix of the derivatives of the normalized function,
divided by $\beta$. Computing it requires only the zero-site problem.
The derivatives distinguish the two ends, so we keep both exchange
parities together for this step. The energy offset gives a null
direction. Regularize the inverse by flooring small eigenvalues.
The optimizer may discard small Boltzmann weights. Its outputs are
proposals and are rounded to dyadics before verification.

## Charged insertions

For exploratory estimates, vary an auxiliary tensor of rank one or two
inserted at one imaginary time, then integrate the time around the circle.
Compute the norm and the one-site moment as quadratic forms in its reduced
matrix elements. A temporal half turn on the auxiliary space permits
antiperiodic Fourier modes in the odd magnetic sectors. For eigenvalues
$a,b$ of the negative auxiliary Hamiltonian, the periodic time integral
at zero frequency and the real integral against an odd harmonic are

```math
\frac{e^{\beta a}-e^{\beta b}}{a-b},
\qquad
\frac{(e^{\beta a}+e^{\beta b})(a-b)}{(a-b)^2+\omega^2},
\qquad \omega = \pi/\beta,3\pi/\beta.
```

Use the continuous value at coincident energies. The second integral
changes sign when the energies are exchanged, as does the half-turn
magnetic coefficient in the angular calculation. The trial search
diagonalizes the two quadratic forms on the well-conditioned subspace
of the norm. These estimates are floating-point diagnostics.

## Checking the uncharged moments

This step takes integer parameters in units of $2^{-42}$. Reuse the
[spin-2 angular constructor](../spin2/scripts/paper_v/transfer/spatial.jl)
to build each total-spin and reflection block of $-H_k$. Its signed
angular factors are obtained by integer square root of an exact rational
after scaling by $2^{200}$, so the truncation error before multiplication
is at most $2^{-100}$. A factor multiplies at most two tensor entries of
modulus below 128. Rounding the result to the nearest multiple of $2^{-46}$
costs at most $2^{-47}$. The diagonal term is exact on this grid.
The constructor checks at most 1024 additions per row and bounds all
final integers before conversion to binary64. Symmetry gives

```math
\lVert A_{\rm true}-A\rVert_2
\le 1024(2^{-100}\cdot 128^2+2^{-47}) < 2^{-36}
```

for each computed center $A$. The degeneracy of spin $J$ is $2J+1$ and
the sum of the weighted block sizes is checked against $5^k(\dim V)^2$.

### Retained eigenspace

Let $V$ now denote an $n\times r$ matrix of proposed orthonormal columns,
$D$ the proposed diagonal spectrum and $R=AV-VD$. Let
$\eta\ge\lVert V^\top V-I\rVert_2$ with $\eta<1$. Write $V=US$ in polar
form with $U^\top U=I$ and $S\ge\sqrt{1-\eta}I$. Put $B=U^\top A U$.
Then $BS-SD=U^\top R$. Adding its transpose gives

```math
(B-D)S+S(B-D)=U^\top R+R^\top U.
```

Test this equality on a unit eigenvector of $B-D$ with eigenvalue of
largest modulus. It gives

```math
\lVert B-D\rVert_2\le \frac{\lVert R\rVert_2}{\sqrt{1-\eta}}.
```

The off-diagonal block $(I-UU^\top)AU=(I-UU^\top)RS^{-1}$ obeys the
same estimate. Replacing the whole matrix by the direct sum of $D$ and
the complementary compression costs at most twice this radius in
operator norm, or once the radius for a complete basis. In particular
the loss from orthogonality is multiplicative even for a cluster of
nearly coincident eigenvalues.

### Discarded eigenspace

For a trial cutoff $b$, compute a lower triangular factor $L$ of
$bI-A+64VV^\top$. Let $e$ bound the norm of the residual after
subtracting $LL^\top$. On the orthogonal complement of the columns of
$V$, the update vanishes, and $LL^\top$ is positive semidefinite.
Consequently the complementary compression of $A$ is bounded above
by $(b+e)I$. For $r=0$ only this check is needed.

Sum the retained exponentials, add the interval from zero to
$(n-r)\exp(\beta(b+e))$ if $r<n$, and multiply by the exponential of
$\beta$ times the symmetric interval for the combined replacement
and angular errors. This follows by Weyl's inequality, irrespective of
the relative ordering of the retained and discarded eigenvalues. The
implementation subtracts a common energy center for numerical range.

### Rounding model

Use the binary64 model and the helpers for upper bounds on Frobenius
norms and $\gamma_k$ from
[VerifiedSpectra](../../julia/src/VerifiedSpectra.jl). Matrix products
require a standard dot-product error bound, with round-to-nearest,
gradual underflow, arbitrary summation order and optional FMA. Check each
computed residual in Frobenius norm. To that norm add the following
bounds on the accumulated rounding errors, with $m$ the largest number
of nonzero entries in a row of $A$.

| Residual | Roundoff allowance excluding underflow |
|---|---|
| $AV-VD$ | $\gamma_{m+6}(\lVert A\rVert_\infty+\lVert D\rVert_2)\lVert V\rVert_F$ |
| $V^\top V-I$ | $\gamma_{n+4}(\lVert V\rVert_F^2+r)$ |
| $bI-A+64VV^\top-LL^\top$ | $\gamma_{n+r+10} W$ |

Here $W=\sqrt n |b|+\lVert A\rVert_F+64\lVert V\rVert_F^2+\lVert L\rVert_F^2$.
These follow by taking the norm of the entrywise absolute product bounds,
using symmetry for $\lVert |A|\rVert_2\le\lVert A\rVert_\infty$.
For each product also charge the number of output entries times the
index of $\gamma$ times $2^{-1021}$ for underflow. The allowance covers
the power-of-two coefficient 64 as well. Use exact rational arithmetic
for combining norm bounds and interval arithmetic for heat traces.

## Checking insertion integrals

For the rank $l$ insertion let $M$ be its reduced matrix from sector
$(K,r)$ to sector $(J,p)$. Here $p,r$ are exchange parities. The other
end contributes the same matrix after reflection, times $pr$. With the
time-reversal factor $(-1)^l$ the untwisted angular weight is thus
$(-1)^l pr$, with the common normalization of all components omitted.
For the odd harmonic use a magnetic component of weight one and a
diagonal half turn in the trace. Equal-spin transitions cancel in the
magnetic sum. For $|J-K|=1$ the angular weight acquires the factor

```math
\frac{(-1)^J(1+\min(J,K))}{(2J+1)(2K+1)}.
```

This is the convention in `Transfer.gridvalues`. For example, when
$K=J+1$, the squared coefficient at outgoing magnetic index $m$ is
proportional to $(J+2-m)(J+1-m)$. The proportionality constant is
$1/(2(J+1)(2J+1)(2J+3))$. Summing with $(-1)^m$ gives the displayed
factor. The reverse transition gives the opposite sign by shifting the
magnetic index by one. For $J=K$ the map $m\mapsto 1-m$ pairs terms
of equal weight and opposite sign.

### Error in one pair of sectors

Write $A,B$ for the two exact blocks of the negative Hamiltonian,
centered by a common scalar. For either cosine the reduced integral has
the form

```math
\int_0^\beta\cos(\omega t)\,
\mathrm{Tr}\left(e^{tA} M e^{(\beta-t)B} M^\top\right)dt .
```

For these blocks we check **complete** eigenspaces. Use the orthogonal
polar factors in the retained-eigenspace estimate. If the two proposed
diagonals are bounded above by $c$ after centering and the replacement
costs are both at most $d$, the error of replacing the generators is at
most

```math
\beta^2 d e^{\beta(c+d)}\lVert M\rVert_F^2 .
```

Indeed interpolate linearly from the replacements to the exact
generators. The Duhamel derivative of each exponential costs its
duration times $d$ and the same exponential majorant. The two
durations add to $\beta$. Use Cauchy–Schwarz on the two matrix
insertions. This argument requires no gap inside either block.

In the two polar bases compute the insertion as $V^\top(M_0 W)$ using
the proposed eigenvectors $V,W$ and the dyadic center $M_0$. With
block dimensions $n,m$, there are at most two orientations of each
coupled state at either end of a matrix entry. Thus

```math
\lVert M-M_0\rVert_F\le 2^{-44}\sqrt{nm}.
```

For Gram errors $h,k$ the polar distances are at most $h,k$. Their
contribution to the product error is at most
$(h+k+hk)\lVert M_0\rVert_F$. Bound the two product errors with
$\gamma_{\max(n,m)+8}$ times the Frobenius norms of the operands.
In bounding the second operand of the outer product, use the spectral
norm $1+k$ for $W$ and include the first rounding error. Propagate
the first error with factor $1+h$. For these block sizes the added
$2^{-900}$ per product also covers gradual underflow.

If $e$ bounds the resulting total Frobenius error and $w$ bounds
$\lVert M\rVert_F$, perturbing the two insertions in the integral
costs at most $\beta e^{\beta c} e(2w+e)$. All scalar summations and
divisions use interval arithmetic. For coincident or nearly coincident
eigenvalues, bound the periodic divided difference by the range of
the derivative on the intervening interval.

For speed the sum over entries skips pairs for which both upper
Boltzmann factors are at most $2^{-64}$. All intermediate exponential
weights are geometric interpolates of these two factors. An allowance
of $\beta 2^{-64}\lVert K\rVert_F^2$ covers all skipped terms in
the computed product $K$. Every other entry uses the closed form
integral with interval arithmetic.

## Interpretation for the projected trace

Each length step assumes a ceiling on the incoming trace. The short-ring
and thermal calculations below supply the first such inputs. Use the
shift $\kappa=4.761248$ for this part. In the history representation, write
$X$ for the bulk kernel at this shift and $X_z$ for the kernel with a
half turn inserted in the trace at time zero. Use the corresponding
half turn in the auxiliary trace when testing $X_z$. The two kernels
are self-adjoint and Hilbert–Schmidt by the same norm and simplex
bounds as before. In a cyclic product of $n$ kernels, placing a rotation
on the history index of the last bond rotates one spin on that bond.
An internal half turn at time zero inserts the product of those half
turns in the thermal trace. These statements follow term by term in
the Duhamel expansion. Expanding the projections on the two axes
therefore gives the four traces of
[Paper V](../spin2/METHOD.md#paper-v-projected-trace) in either order.

For the spatial comparison, let $P_D$ average the identity and the
three coordinate half turns. On the untwisted history space retain
$P_D$. On the half-turned space retain odd magnetic weights, with trace
coefficient $3/2$. This gives the following groups for even powers.

- The uncharged trial is rotationally invariant. Test the singlet
  sector with its Rayleigh quotient and variance.
- A static insertion transforming as spin two gives a rank-two
  multiplet. The map taking a tensor component to the corresponding
  history function is equivariant, so a nonzero norm gives the whole
  irreducible copy. The dimension fixed by $P_D$ is
  $(5+3\cdot1)/4=2$. This yields two weights.
- Insert a rank-one tensor of magnetic weight one and integrate
  its time $u$ against $e^{i\pi u/\beta}$. Moving the insertion through
  the half turn changes its sign. Translating all times modulo $\beta$
  and applying the half turn to each label passing the seam is a
  unitary group commuting with $X_z$. The time integral thus selects
  an odd frequency, distinct from its negative. A perpendicular
  coordinate half turn reverses magnetic weight and commutes with
  the time translations. Complex conjugation reverses both quantum
  numbers. Every signed Rayleigh estimate in this subspace therefore
  gives four spectral weights of the same sign, with total coefficient
  $4\cdot 3/2=6$. Estimates of opposite signs refer to disjoint
  eigenspaces.

For the insertion calculation, the complex conjugate auxiliary trace
has the time-reversed tensor. This is $(-1)^l$ times its adjoint in
the real reduced convention. The two insertion times give a factor
$\beta$ times an integral in their difference, since the antiperiodic
boundary condition cancels the sign of the odd Fourier harmonic.
Taking the real part gives the cosine integral above. The common
factor $\beta$ and the fixed component normalization cancel in the
quotient. Multiplying the Rayleigh quotients by $e^{(c-\kappa)\beta}$
converts to the scalar comparison shift. The variance multiplier is
the square of this factor and is below one.

### One comparison

At even incoming length $n$, suppose the total is at most $S$.
Subtract the lower bounds for the three charged groups, raised to
the power $n$ with multiplicities $2,6,6$, to leave room $R$.
Let $[l,u]$ enclose the shifted singlet Rayleigh quotient and $v$
bound its variance. Require $0<l^n\le R<2l^n$. The singlet operator
has a positive largest eigenvalue at least $l$ and every remaining
eigenvalue has smaller modulus by the room bound.

If the largest eigenvalue were at least $u+d$ for $d>0$, the supremum
of the remaining singlet spectrum would be at least $l-v/d$.
Indeed, for the two largest spectral values $x,y$ and trial mean $r$,
the expectation of $(X-x)(X-y)$ is nonnegative. It follows that
$v\ge(x-r)(r-y)$. Thus

```math
(u+d)^n+\max(0,l-v/d)^n>R
```

excludes that possibility. The checker uses the rational displacement
search and power bounds of
[the scalar replay](../spin2/scripts/paper_v/scalar/finite.jl).
For the step to $m>n$, raise the weights to $m/n$. For fixed singlet
weight, convexity maximizes the sum by assigning the remaining mass
to one of the groups or to one extra state. Maximizing over the
singlet interval likewise uses only endpoints. This argument also
covers residual coefficients at least one, since concentrating their
whole mass in a single unit coefficient can only increase the result.

### Keeping the mass required by the variance estimate

The preceding comparison uses the variance to restrict the first
eigenvalue, then makes the entire residual available to a charged group.
The same variance argument also forces a second singlet weight when
the first eigenvalue exceeds the trial interval. Keeping this weight
can reduce the final maximum.

Suppose the displacement test excludes $x\ge u+d$. Split the range up
to this threshold into intervals of width $d/k$. In the first interval
include all $x\le u+d/k$ and use the old lower bound $l^n$. In an
interval $u+a\le x\le u+b$ with $a>0$, require

```math
(u+a)^n\le x^n\le(u+b)^n,\qquad
w\ge \max(0,l-v/a)^n .
```

Here $w$ is the weight of the second singlet at the incoming length.
To see the last inequality, apply the variance bound with $x-r\ge a$.
If $l-v/a$ is nonpositive the lower bound is zero, so a missing second
state makes no difference. Otherwise the spectrum contains a positive
second eigenvalue at least this large, disjoint from the charged states.

Give the free group of multiplicity one this lower bound on $w$. It
can still absorb *all* extra weights. Indeed for any nonnegative $s,t$
and $p=m/n>1$ one has $(s+t)^p\ge s^p+t^p$. In particular the score
after combining unassigned mass with this group dominates leaving
it in additional uncharged states. After subtracting the required
weights, skip an interval only if their sum exceeds the ceiling.
The same endpoint and convexity argument applies within each interval.
Take the maximum of the resulting upper bounds. The implementation uses
eight intervals. All lower bounds are rounded down and upper bounds up.

The argument applies also to a thermal step from $\beta$ to $\gamma$.
For energy mean in $[l,u]$ and variance at most $v$, suppose the least
singlet energy is $E$ and $\beta(l-E)$ lies in $[a,b]$ with $a>0$.
The second energy is at most $u+\beta v/a$, by the same quadratic
inequality for the negative Hamiltonian. Hence the required weights are

```math
 e^{-\beta l +a}\le e^{-\beta E}\le e^{-\beta l+b},\qquad
 w\ge e^{-\beta u-\beta^2 v/a}.
```

This time use $p=\gamma/\beta$ and $e^{-\beta u}$ as the first-interval
lower bound. The scalar argument requires input enclosures for the
thermal trial and its charged groups.

## Short projected moments at inverse temperature three

This step uses the [Julia seed code](../spin2/scripts/paper_v/seed/)
in the sibling model. It only needs spin configurations and phases.
All traces in this section use the shift 4.761248. For a spatial seam
$g$ and an insertion $h$ at time zero write $Z(g,h)$ for the shifted
trace on the ring. Let $z$ be a half turn and $C$ a rotation through
$2\pi/3$. For each length $n$ from 2 through 8 form

```math
\begin{aligned}
A_n &= (Z(1,1)+3Z(z,1)+8Z(C,1))/12,\\
B_n &= (Z(1,1)+3Z(z,1)-4Z(C,1))/12,\\
X_n &= (Z(1,z)-Z(z,z))/8.
\end{aligned}
```

All three sequences are power sums with unit weights, including on
odd rings where signs matter. For $A$ project the ordinary transfer
onto the trivial representation of the tetrahedral rotation group.
There are three half turns and eight rotations through $\pm 2\pi/3$.
For $B$ use either nontrivial one-dimensional character of the cyclic
quotient by the four coordinate rotations. The two classes of order
three have four elements each, and their character values add to
$-1$. Their traces are equal by rotation invariance. The projectors
commute with the self-adjoint transfer so the powers restrict to the
projected spaces.

For $X$ project the half-turned transfer onto odd magnetic weights.
The trace difference is twice the projected power sum. Each nonzero
eigenvalue occurs in groups of four by the weight and frequency
symmetries above, so division by eight leaves integer multiplicities.
Indeed the time translation through $\beta$ equals the half turn,
hence acts by $-1$ on this space. On every nonzero finite-dimensional
eigenspace the Fourier labels are odd multiples of $\pi/\beta$. Neither
the magnetic label nor the frequency can vanish. Taking one copy per
quartet works simultaneously for every power. Absolute convergence
for powers at least two follows from the Hilbert–Schmidt bound.

The combination $A_n+2B_n+6X_n$ is exactly the projected trace.
At length 16 simply squaring the eighth moments is an upper bound.
The polynomial argument gives a stronger bound. For each
sequence the code checks two real quartics $q$ with zero constant
coefficient. On the chosen ray $s x\ge u$ with $s=\pm1$, all Taylor
coefficients of $q(s(u+t))$ in $t$ are nonnegative. It checks

```math
q(su)^2 > \sum_i q(x_i)^2
```

by expanding the right hand side in moments two through eight. This
excludes every eigenvalue on the ray. Both signs therefore give
$x_i^8\le u^8$. Writing $b$ for the upper eighth moment and checking
$u^8\le b\le 2u^8$ gives the sixteenth moment upper bound
$u^{16}+(b-u^8)^2$ by convexity.

### Computing the moments

Rotate the magnetic basis at site $j$ around the third axis by an angle
linear in $j$, distributing a seam angle $\theta$ into equal phases
$e^{\pm i\theta/n}$ on all exchange terms. In the fixed-magnetization
basis, use translation orbits of size $d$ and their normalized Fourier
sums at momenta $2\pi k/n$ for which $kd$ is divisible by $n$.
One exchange on a source representative, with target obtained by
a translation of a second representative, has the phase of that
translation multiplied by the seam phase. The $d$ translated sources
give the normalization $\sqrt{d/d'}$ for target orbit size $d'$.
Reflection followed by complex conjugation preserves the block.
For a reflected orbit pair exchanged with phase $e^{i\phi}$ use their
normalized sum and difference with this relative phase, multiplying
the difference by $i$. For a fixed orbit use the half phase. The
resulting matrix is real. The code accumulates real parts for one
orientation and adds its transpose. Conjugation followed by spin
reversal pairs positive and negative magnetizations. Inserting $z$
multiplies the trace at magnetization $m$ by $(-1)^m$.

The angular grid has step $\pi/(60n)$ and reduces cosine arguments to
$[0,\pi/2]$. The alternating Machin sums err by less than $10^{-26}$.
Rounding the angle on the $10^{-22}$ grid costs less than $10^{-21}$.
Through degree 32 the cosine remainder is below $10^{-30}$ and the
sum of all term rounding errors is less than $10^{-20}$. The square
roots are truncated on a $10^{-17}$ grid. Allowing binary64 conversion
and products, an individual term of magnitude at most nine has
absolute error below $10^{-13}$. The checked row count is at most 128
before the diagonal shift. A dot-product allowance $\gamma_{132}$ on
the absolute row sum, including the shift, puts the operator error
below $10^{-10}$ by symmetry.

For small blocks the core verifies every eigenvalue. For large blocks
the [spectrum checker](../spin2/scripts/paper_v/seed/spectrum.jl)
bounds the Gram and eigenvector residuals by $1.2\cdot10^{-11}$
and $1.1\cdot10^{-9}$ with pairwise Gram summation and sparse
matrix products. It checks a Cholesky witness for the complement
starting above 12.99. The polar argument used above and rounding
to the $10^{-9}$ grid give the stated $12\cdot10^{-9}$ energy radii.
The omitted states use a lower cutoff 12.94, including any discarded
proposals above 12.95. All signed sums and the final comparisons
use integer and rational arithmetic.

## Thermal trial functions

At a fixed even length $n$ use a rotationally invariant periodic matrix
product state for the singlet. As for the spatial proposals, start from
the tracked dimension-295 tensor and truncate its virtual multiplets.
Balance it by a diagonal similarity using the fourth root of its
stationary density. The proposal minimizes the finite-ring energy in
the reduced coefficients. With the ordinary transfer $M$ and the
two-site transfer $B$ of one bond including a constant $c$, the
objective is

```math
n\frac{\mathrm{Tr}(B M^{n-2})}{\mathrm{Tr}(M^n)}.
```
In the derivative with respect to $M$, the matrix multiplying $dM$
inside the numerator trace is the coefficient of $t$ in
$(M+tB)^{n-2}$. Binary powering modulo $t^2$ gives this coefficient.
The search can omit large angular momenta. Its quantized output must
be checked on **all** sectors.

### The second moment

Use the [cluster constructor](../spin2/scripts/paper_v/trials/clusters.jl)
with bond shift $19/4$. Here $M$ is the zero-degree channel and $B$ is
the first bond insertion. Denote the connected degree-two channels on
two and three sites by $C$ and $D$. They already include the division
by $2!$. Write $R$ for the coefficient of $t$ in $(M+tB)^{n-3}$.
For $n\ge4$ the unnormalized second moment is

```math
n\,\mathrm{Tr}\big(BR + 2 C M^{n-2} + 2 D M^{n-3}\big).
```
Indeed the ordered pair of bonds is either disjoint, equal, or
overlapping. For disjoint bonds there are $n-3$ positions for the
second bond after fixing the first. These give exactly the terms of
$R$. The remaining terms are the square of a single bond and the sum
of the two orderings on a pair of adjacent bonds. Translation gives
the factor $n$. Trace each angular block with multiplicity $2J+1$.
Use integer centers with the Frobenius radii of
[the ball arithmetic](../spin2/scripts/paper_v/trials/arithmetic.jl).
The energy is shifted to $c=4.761248$ after normalizing. The variance
is unchanged by this shift.

### Filtering a thermal singlet

At 36 sites replace the singlet $v$ by $f(G)v$ for a quadratic $f$ and
$G=H+19n/4$. The scalar operator $G$ preserves total spin. To evaluate
this trial, the [moment recurrence](../spin2/scripts/paper_v/trials/moments.jl)
uses the connected cluster transfers $K_{l,j}$ with $l$ bonds and
$j$ insertions of shifted bond terms. They sum all ordered words on
the cluster that use every bond at least once, divided by $j!$.
The transfer consumes $l+1$ sites. Also take $K_{0,0}=M$.

For a line of $r$ sites, set $R_{0,0}=I$, with out-of-range coefficients
zero. Decomposition at the first connected component gives

```math
R_{r,d}=\sum_{l,j}K_{l,j}R_{r-l-1,d-j}.
```

Disjoint components act on disjoint sites. The factorials account for
all interleavings. For the ring and $1\le d\le6$, this gives

```math
\langle v,G^d v\rangle
=n(d-1)!\sum_{l,j>0}j\,\mathrm{Tr}(K_{l,j}R_{n-l-1,d-j}).
```

In fact each word has $d$ choices of a marked insertion. Fix the
start of the component containing the mark, multiply by $n$ for its
translations and by $j$ for the choices of the mark in the component.
There is an unused bond since $n>d$. Removing the marked component
leaves the line in the formula. Its degree never exceeds five.

If $m_i$ denote the moments, the numerator for the filtered expectation
of $G^r$ is $\sum_{i,j=0}^2 f_i f_j m_{r+i+j}$ for $r=0,1,2$.
The checker selects rational coefficients from the moment centers
and verifies the lower bound on the new norm is strictly positive.
It bounds the variance by the second moment centered at the estimated
mean, which dominates the variance even with an inexact center.
The test on eight sites compares all six normalized moments, filtered
mean and variance against a direct calculation with integer amplitudes.

At 54 sites the same six moments are computed by balanced products
in [the medium-ring code](../spin2/scripts/paper_v/trials/medium.jl).
To see the change of recurrence, put
$A=\sum K_{l,j} x^{l+1}y^j$. The ring moment of order $d<n$ is

```math
 n d!\,[x^n y^d]\sum_{r\ge1}\mathrm{Tr}(A^r)/r .
```

Choosing a starting site marks the first of $r$ blocks. Dividing by
$r$ counts each cyclic decomposition once. This works also for
periodic words, since block boundaries on the labeled ring are distinct.
For a term $Q$ of bidegree $(i,j)$ with $i\le j$, replace $A$ by
$A-Q+AQ$. This multiplies $I-A$ on the right by $I+Q$. The trace
logarithm changes only by a series in powers of $Q$, by multiplicativity
of the determinant. None contributes when $n>d$. Eliminate in order
of increasing $j$, dropping terms of degree greater than six in $y$.
Every initial bidegree has $i\le j+1$, and the substitution preserves
this. At the end $i=j+1$ for every remaining term. The only required
power for order $d$ is therefore $r=n-d$. The coefficient can be
obtained by binary multiplication and a final trace pairing.

The interchanges of bra and ket commute with every connected channel
since the bond is real symmetric and all orderings are summed. Resolve
the resulting signed transpose on the multiplicity spaces into both
parities. Each mixed orbit contributes a normalized sum or difference.
The verifier charges errors from the square roots in these basis
changes and from rounding the products to the Frobenius radii.
It also checks an integer positive-definiteness witness for the
norm of the transfer by applying the transfer and its adjoint to
a positive block matrix.


More explicitly, for $T$ the one-site completely positive transfer,
$B>0$ with $TT^*(B)<1.001B$ gives spectral radius at most $1.001$
by positivity in the order interval $[-B,B]$. This bounds the
operator on Hermitian matrices in the order-unit norm, and its
complexification has the same spectral radius. Since $TT^*$ is
positive semidefinite in the Hilbert–Schmidt inner product, this
also gives $\|T\|_2^2\le1.001$. The code checks the two strict
matrix inequalities by fraction-free elimination and verifies
$1.001^n<1.21$ in integers.

### Charged trials

Let $P_s,B_s,C_s$ be real matrices except that the twisted trials
allow complex $B_s$. A nonzero entry in these three matrices has
row minus column magnetic charge $s$, $s+1$, $s+2$, respectively.
For the ordinary trial take the coefficient of $t^2$ in

```math
\mathrm{Tr}\prod_{a=0}^{n-1}
\left(P_{s_a}+(-1)^a t B_{s_a}+t^2 C_{s_a}\right).
```
This is in the magnetization $-2$ sector. On an even bipartite ring
its minimum energy is attained at spin two. To see this, change signs
on one sublattice by $(-1)^{2-m}$. The exchange moves now have negative
matrix elements and connect every configuration at fixed magnetization
by transport of spin units around the ring. The minimum vector has
strictly positive coefficients by Perron–Frobenius. It has definite
total spin because it is simple in this magnetization sector.

To identify that spin, realize each site as four symmetrized spin halves.
Form singlet pairs across the sublattices, leaving two unpaired halves on
each sublattice, all pointing down. After the sign change all coefficients
have a common sign, which survives the local symmetrizations. The vector
is nonzero, has total spin two and overlaps the minimum vector. Thus the
trial upper bounds a spin-two energy, contributing two fixed components
under the group of coordinate half turns.

For the half-turned bond use the coefficient of $t$ in

```math
\mathrm{Tr}\left(\prod_{a=0}^{n-1}
 \left(P_{s_a}+e^{i\pi k a/n}t B_{s_a}\right) U\right),\qquad
U_{jj}=(-1)^{m_j},\qquad k\in\{1,n+1\}.
```
It has magnetization $-1$. Translation moving the spin past the seam
includes a half turn on that spin and commutes with the twisted
Hamiltonian. Moving a tensor past $U$ introduces $(-1)^s$ on $P_s$
and $(-1)^{s+1}$ on $B_s$. The first factor cancels the spin rotation,
and the extra minus sign compensates $e^{i\pi k}=-1$ at the wrap.
Thus translation selects one eigenphase $e^{\pm i\pi k/n}$, with the
sign depending on the direction convention. Complex conjugation
reverses this phase. A perpendicular half turn reverses magnetization
and preserves the phase. These give four distinct sectors for each
$k$, disjoint for $n\ge4$. Each energy upper bound supplies four
weights with projection coefficient $3/2$ apiece.

In both constructions, the two-site bond expectation times $n$ is the
energy by translation symmetry. The
[charged verifier](../spin2/scripts/paper_v/seed/charged.jl) convolves
the powers of the insertion variable in the ket and bra independently.
Its inputs are integer magnetic charges and dyadic matrices. It tracks
matrix multiplication errors in Frobenius norm, using four real
products per complex product. It requires a strictly positive lower
bound on the norm before forming the energy ratio.

## A local trial for the bulk energy

Write $a=-\lim_{L\to\infty} E_0(L)/L$. This limit exists because
the open-chain ground energies plus 6 are subadditive and closing one
bond changes the energy by at most 6. Indeed the bond $h$ has eigenvalues
$-6,-5,-3,0,4$. A separate application of reflection positivity gives
$E_0(L)+aL\le0$ on even rings with $L\ge4$. For each positive
$\beta$, the ordinary $Z_L(\beta)^{1/L}$ is nonincreasing at even
lengths by the power-sum representation of the spatial transfer
operator. Equivalently one can take the Trotter limit of this
inequality for the two-site Gram matrix of the paper. Compare two
fixed lengths, take logs and divide by $\beta$, then send $\beta$
to infinity and the larger length to infinity in that order.

### Matching the virtual densities

Take real square matrices $A_s$ with
$A_s^\top=(-1)^s A_{-s}$ for $s=-2,\ldots,2$, and a positive
diagonal matrix $X$. Set

```math
T(X)=\sum_s A_s X A_s^\top=Z,\qquad
B_s=X^{1/2}A_s X^{1/2},\qquad Y=X^{1/2}ZX^{1/2}.
```

The left and right densities $\sum_s B_s B_s^\top$ and
$\sum_s B_s^\top B_s$ both equal $Y$. Each $B_s$ therefore vanishes
on the kernel of $Y$ from either side. Use $R=Y^{-1/2}$ on the support
and zero on the kernel. A trial on $L$ sites has matrix amplitudes

```math
B_{s_1}R B_{s_2}R\cdots R B_{s_L}.
```

Trace over both free matrix indices, or equivalently take the mixture
of the corresponding unnormalized vectors. Summing out one end site
inserts $RYR$, the identity on the required support. Consequently the
squared norm is $t=\mathrm{Tr}\,Y$ for all lengths, and the two-site
density on every open bond is the Gram matrix of
$W_{su}=B_s R B_u$, divided by $t$. We check $t>0$.
The expectation on the closing bond contributes $O(1/L)$ per site,
so the negative expectation on this common open bond is a lower
bound on $a$.

The inverse in $R$ could be very ill-conditioned. Instead compute with
$V_{su}=B_s X^{-1}B_u=X^{1/2}A_s A_u X^{1/2}$. With the Frobenius
inner product summed over both physical indices,

```math
\begin{aligned}
 \lVert W\rVert^2&=t=\mathrm{Tr}(XZ),&
 \lVert V\rVert^2&=\mathrm{Tr}(Z^2)=z_2,\\
 \langle W,V\rangle&=\mathrm{Tr}(Y^{3/2}X^{-1}),&
 \lVert W-V\rVert^2&\le \lVert Z-X\rVert_F^2.
\end{aligned}
```

For the inequality write $x_2=\mathrm{Tr}(X^2)$. In the two
eigenbases of $Y$ and $X$, sum $3y\le x^2+2y^{3/2}/x$ over pairs
of eigenvalues, weighted by the squared overlaps. This gives
$3t\le x_2+2\langle W,V\rangle$, including when $Y$ is singular.
No spectral gap of $T$, lower bound on $X$ beyond positivity or
commutation of $X$ and $Y$ is needed.

Put $g=-\langle V,h V\rangle$ and $d=x_2+z_2-2t$.
Cauchy–Schwarz bounds the change in the bond numerator by
$6\sqrt d(\sqrt t+\sqrt{z_2})$. Thus $a>b$ follows from the
two rational inequalities

```math
 g-bt>0,\qquad (g-bt)^2>72d(t+z_2).
```

### Exact contractions

For a physical matrix $M$ put
$T_M(X)=\sum_{s,u}M_{us}A_s X A_u^\top$.
By the transpose rule $T_z^*=-T_z$ and $T_+^*=-T_-$ for the
insertions $S^z$ and $S^\pm$. Also $T_+(X)=T_-(X)^\top$.
Contracting the physical bond therefore gives

```math
 g=-\langle X,(T_z^2+(T_+T_-+T_-T_+)/2)X\rangle
   =\lVert T_z(X)\rVert_F^2+\lVert T_+(X)\rVert_F^2.
```

Label the virtual basis by spin, multiplicity and magnetic index
$(i,r,a)$. Write $C_i(a)=\binom{2i}{i+a}$. The trial stores
$X_{ir}$ repeated for every $a$ and multiplicity matrices $U_{ij}$
for $i\le j$ with $|i-j|\le2\le i+j$. Both are integers scaled by
$2^{-60}$. Use $U_{ji}=U_{ij}^\top$. Within these blocks the only
nonzero letters are at $s=a-b$ with $|s|\le2$,

```math
 (A_s)_{ira,jvb}=(U_{ij})_{rv}\,p_{ij}(a,b)
       \sqrt{C_2(s)C_j(b)/C_i(a)}.
```

For $i\le j$, $p$ is the integer table from
[raw](../spin2/scripts/paper_v/transfer/angular.jl) at rank two.
For $i>j$, set $p_{ij}(a,b)=(-1)^{a-b}p_{ji}(b,a)C_i(a)/C_j(b)$.
On each diagonal block check this same law and symmetry of $U_{ii}$.
These are definitions of trial entries. Optimality or a particular
normalization of the angular tables is irrelevant to the bound.

For fixed outer labels $(i,a),(j,b)$, the contribution through spin
$k$ is $U_{ik}X_k U_{jk}^\top$ times

```math
\frac{\sum_c p_{ik}(a,c)p_{jk}(b,c)\,C_k(c)C_2(a-c)\,w(a-c)}
     {\sqrt{C_i(a)C_j(b)}}.
```

For $T,T_z$ use $b=a$ and $w(s)=1,s$ respectively. For $T_+$
use $b=a+1$ and $w(s)=2-s$, since
$C_2(s+1)/C_2(s)=(2-s)/(3+s)$. The denominator becomes rational
in every squared norm and diagonal trace. [Bulk.jl](src/Bulk.jl)
takes the Gram matrix of the integer multiplicity products, contracting
the remaining factors with exact rationals. The product-basis regression
instead builds all five letters and applies the two-spin Hamiltonian
directly.

## Long periodic trials

For 80, 160 and 256 sites use a single periodic trial of dimension 686,
obtained by rounding the bulk letters in a different basis. Its
amplitude at a word is the trace of the product of its letters.
The local trial for the limiting energy does not require the
spectral estimates below.

### Matrices and symmetry sectors

Use the normalized rank-$s$ matrices $E^s_m(i,j)$ from
[angular.jl](../spin2/scripts/paper_v/transfer/angular.jl).
The entry at $a-b=m$ is the primitive integer entry of `raw(i,j,s)`
times $\sqrt{C_s(m)C_j(b)/C_i(a)}$, divided by the square root of the
squared highest-component norm returned alongside the table. These
are unit Frobenius norm angular momentum tensors. One way to see the
normalization is to apply the raising commutator to the first row of
the recursion, which gives zero. The remaining rows apply the lowering
commutator divided by the spin-$s$ ladder coefficient in this gauge.
Distinct spins are orthogonal by the Casimir and the different magnetic
indices have disjoint support. The transpose rule is

```math
 E^s_m(i,j)^\top=(-1)^{i+j+m} E^s_{-m}(j,i).
```

It follows by reversing the two angular indices in the normalized
spin coupling, with highest-component sign fixed by the first
coefficient in `raw`. For the trial letters use $s=2$ and round the
reduced coefficients $U_{ij}$ times the square root of the
highest-component norm to multiples of $2^{-51}$, checking ties by
integer squaring. Complete lower blocks by signed transposition.
Taking a trace closes the virtual indices and gives a singlet.

Let $T$ join the same letter in the bra and ket. Let $B,C,E$ join
two or three successive letters with the following insertions between
the physical indices, writing $K=h+4.761248I$,

```math
 B:\ K,\qquad C:\ K^2,\qquad E:\ K_{12}K_{23}.
```

Either order of the last product gives the same real expectation.
The sibling `triples` constructs the reduced products. On two sites
the coefficient for total spin $s$ is $s(s+1)/2-6+4.761248$.
For three sites, first couple the left pair on one side and the
right pair on the other, then change coupling order with the inner
products computed by `recouple`. In `tensorproduct` and `channel`
the coefficients are Frobenius inner products with the normalized
output tensor, evaluated at the highest component. Equivariance
makes this one component sufficient.

The operator space splits into spins $q=0,\ldots,12$. Use one
copy of the multiplicity problem, with weight $2q+1$.
At magnetic index zero the involution of matrix transposition
acts on a pair of blocks $i,k$ by exchanging them, transposing and
multiplying by $(-1)^{i+k}$. Its parity $p$ selects symmetric or
antisymmetric combinations with factors $1/\sqrt2$ off the diagonal.
All four insertions commute with rotations. $T,B,C$ commute with
transposition because their physical insertions are real symmetric.
They are self-adjoint by the transpose law, invariance under reversal
of the physical sites and spin rotation by $\pi$ about the $y$ axis.
Only the diagonal compressions of $E$ are used. The sum of the
dimensions with magnetic multiplicity must be $686^2$.

### Retained modes and their responses

In each sector let $M$ be the computed dense approximation to $T$,
and let $z_i,v_i$ be trial eigenpairs. Choose a cutoff $r$ in a gap
of the proposed absolute spectrum. For each sign $\sigma$ check a
Cholesky residual for

```math
 r I-\sigma M+2V_\sigma V_\sigma^\top ,
```

where $V_\sigma$ consists of just the columns with that sign.
The argument in [Discarded eigenspace](#discarded-eigenspace)
bounds the number of eigenvalues above $r+2\cdot10^{-6}$ of
$\sigma T$ by the column count. Both signs matter.

For each column bound
$\lVert Tv_i-z_i v_i\rVert/\lVert v_i\rVert$ by $\rho_i<10^{-9}$.
Each interval $z_i\pm\rho_i$ therefore contains an eigenvalue.
The intervals are disjoint and lie outside the enlarged cutoff.
The sign counts prove simplicity and completeness there. Let $g_i$
be the minimum distance from $z_i$ to the other centers or the enlarged
cutoff, less $2\cdot10^{-9}$. Write $\lambda_i,x_i$ for the true
eigenpair. After choosing the sign of the unit vector $x_i$,

```math
 \lVert v_i-x_i\rVert
 \le |\lVert v_i\rVert-1|+\sqrt{2}\rho_i/g_i.
```

Indeed the orthogonal projection of the normalized trial away from
$x_i$ has norm at most $\rho_i/g_i$.

Suppress the index $i$. Compute $b,c,d$ as expectations of $B,C,E$
in $x$. The disjoint bonds also need the response

```math
 f=(B-bI)x,\quad L=\lambda I-T,\qquad u=f^\top L^\dagger f.
```

The iteration `deflated` only supplies a candidate $y$. For **any**
$y$ the difference between $u$ and $y^\top(2f-Ly)$ equals
$(f-Ly)^\top L^\dagger(f-Ly)$. It is bounded in absolute value by
$\lVert f-Ly\rVert^2/g_i$. Indeed $f$ is orthogonal to the kernel
and the inverse on its complement has norm at most $1/g_i$.

### Summing the powers

Use [sector_moments](../spin2/scripts/paper_v/scalar/moments.jl)
with rational centers and radii. For norm, first moment and second
moment of the shifted periodic Hamiltonian, each retained mode gives

```math
 \lambda^n,\qquad n\lambda^{n-2}b,\qquad
 n\left(\lambda^{n-2}c+2\lambda^{n-3}(d+u)
           +(n-3)\lambda^{n-4}b^2\right).
```

In fact the equal and adjacent bonds give the $c,d$ terms. For
disjoint bonds sum
$\mathrm{Tr}(B T^j B T^{n-4-j})$ over $j=0,\ldots,n-4$.
In the eigenbasis of $T$ the off-diagonal sum uses the divided
difference of the power $n-3$. Splitting it by eigenvalue produces
the response term, with both orderings. This split is only needed
for pairs with at least one retained mode.

If $m$ is the sector dimension and $r'$ the enlarged cutoff, the
omitted norm is bounded by $m(r')^n$. For the first moment use
$n\sqrt m\lVert B\rVert_F(r')^{n-2}$. The equal and adjacent
bond terms have corresponding bounds with $C$ and $2E$ and powers
$n-2$ and $n-3$. Disjoint pairs both in the remainder cost at most
$n(n-3)\lVert B\rVert_F^2(r')^{n-4}$. With a retained partner,
the omitted part of the divided difference costs at most
$2n\lVert B\rVert_F^2(r')^{n-3}/g$, with $g$ a lower bound on
the separation from the omitted spectrum. Sum with multiplicities
and center at the estimated energy before dividing the upper
second moment by the lower norm.

### Numerical error bounds for the long trial

[Long.jl](src/Long.jl) uses Julia arithmetic throughout. It reuses
the sibling's angular tables and `Block` error bounds. None of the
native kernels from the external archive are needed. The angular
factors before conversion are signed multiples of $2^{-62}$,
truncated with an integer square root. Charge $3\cdot10^{-19}$ per
factor. The pair weights are rational with denominator dividing
$10^6$ and absolute value below 9. The product of such a weight
with a recoupling coefficient therefore needs at most
$8\cdot10^{-18}$ absolute error. The reduced blocks are formed at
256-bit precision. Their stored radii include $6\cdot10^{-18}$ times
the product of Frobenius norms per small matrix product and
$10^{-19}$ times the sum of norms per addition, each far above
the roundoff at this precision for dimensions at most 40.

* Each entry of $M$ uses at most two terms. Each has one angular
  factor of magnitude at most 4 up to conversion, two exact dyadics
  of magnitude at most one, and parity normalization at most
  $\sqrt2$. Allowing $\gamma_{10}$ for these operations and the
  angular errors costs less than $2\cdot10^{-14}$ per entry. With
  dimension at most 6500 this gives Frobenius error below
  $2\cdot10^{-10}$. For the Cholesky test add this to the residual
  bound as in [Rounding model](#rounding-model), with update weight
  two. Twice the lower triangular residual norm bounds the symmetric
  norm. Require the total to be below $10^{-6}$.
* For actions on columns, work directly in the spin blocks.
  One summand is $w A X D^\top$ on a multiplicity matrix $X$.
  Bound the Frobenius norm of this operator by
  $(|w|+3\cdot10^{-19})(a+e_a)(d+e_d)$, where $a,d$ bound the
  center norms of $A,D$ and $e_a,e_d$ their errors. For the
  construction error use
  $3\cdot10^{-19}(a+e_a)(d+e_d)+|w|((a+e_a)e_d+e_a d)$.
  Add the bounds for like input and output blocks, then take the
  Euclidean norm over block pairs. This also covers a coefficient
  rounded to zero. Call the resulting bounds $F$ and $e$.
* For each input column of norm $h$, apply the error bound
  $h(e+\gamma_{120+2kl}F)$, with $k$ terms and $l$ possible
  input blocks. The two inner products have lengths at most 34 each.
  The remaining budget covers conversion to binary64, the expansion
  and projection of the parity pairs, scaling, and up to $kl$
  accumulated contributions. This follows by the dot-product bound
  applied to absolute entries, using Frobenius norms in each block.
  The block norm bounds and final radius each include a factor
  1.001 and an absolute floor $10^{-90}$. These cover positive
  bound evaluation (fewer than $10^6$ terms) and gradual underflow.
  With input norms below $10^6$, block norms and weights below 100,
  even $10^{20}$ errors of $10^{-300}$ amplified by $10^{30}$
  are negligible on that scale.
* For a sandwich, the change in the two vectors costs at most
  $2.01F\lVert x-v\rVert$ in addition to the action error.
  If $e_r,e_l$ bound the errors in $f,Ly$, add $e_r+e_l$
  to the residual norm and $h(2e_r+e_l)$ to the response error,
  now with $h=\lVert y\rVert$. These short scalar products use
  256-bit precision with lengths below 6501. Conversion of the
  resulting centers adds $2\cdot10^{-16}$ times their magnitude
  plus $10^{-18}$. The positive error sums include 1 percent
  slack. Finally the binary64 endpoints used by the rational
  moment calculation are converted exactly.

## Twisted trials from a virtual spin-one operator

On a ring of even length $n$, take rotationally covariant site matrices
$A_s$ and a magnetic component $Y$ of a rank-one tensor on the virtual
space. With $U$ the virtual half turn in the preceding charged trials,
the amplitudes are

```math
 \sum_{d=0}^{n-1} z^d\,
 \mathrm{Tr}\big(U A_{s_1}\cdots A_{s_d}Y A_{s_{d+1}}\cdots A_{s_n}\big),
 \qquad z=-e^{i\pi k/n},\qquad k\text{ odd}.
```

Here $Y$ raises virtual magnetic weight by one. Moving it through $U$
costs $-1=z^n$. This is a special case of the previous trial with
$B_s=Y A_s$ and momentum index $n+k$. The two labels used at long
lengths are $k=1,3$. Both conjugate pairs are distinct. At either
length they supply two separate groups of six in the projected mass.

### Computing the norm and energy

Use [the angular reduction](../spin2/scripts/paper_v/trials/angular.jl)
of the doubled transfer. Write $E$ for the site and $H$ for a pair of
sites with the bond shifted by $19/4$. The two links act by $Y$ in
the two layers, with magnetic differences $+1,-1$. Call them $U_1,V$
respectively. The magnetic contraction closes with $(-1)^m$ at
the seam. The code checks the angular factors for every admissible
magnetic index, including zeros. In the following formulas sums over
angular sectors and their magnetic factors are understood.

Fix the first link by translation and divide both contractions by
$n$. At a coincident pair the norm is the trace of the joint link
times $E^n$. The single bond crossing the link gives the joint
two-site insertion times $E^{n-2}$. The other bonds are accounted
for below. Write $C$ for the first link with the magnetic trace
factor of the pair included, $J$ for a bond centered on that link.
To build $J$, a generator on a physical site is the commutator
of the virtual generator with the site transfer by covariance.
Sum the two generators with coefficients $1,1/2,1/2$ for the
longitudinal and two opposite ladder pairs. The term $19E C E/4$
accounts for the bond shift. The joint insertion uses the same
construction around both links.

For $t\ge1$ put
$S_t=\sum_{i=0}^{t-1}z^i E^i V E^{t-1-i}$.
Let $D_t$ denote the directional derivative of $E^t$ in direction $H$
and $R_t$ the corresponding derivative of $S_t$ with the terms
differentiating a factor before $V$ multiplied by an extra $z$.
Indeed $H$ consumes two sites. Splitting $t=a+b$ gives

```math
 \begin{aligned}
 S_t &= S_a E^b+z^a E^a S_b,\\
 R_t &= R_a E^b+S_a D_b+z^a E^a R_b+z^{a+1}D_a S_b .
 \end{aligned}
```

For $S=S_{n-1}$ and $R=R_{n-1}$ add the following terms to the
coincident-pair calculation,

```math
 \begin{aligned}
 Z_{\rm add} &= \mathrm{Re}\,z\,\mathrm{Tr}(E C E S),\\
 W_{\rm add} &= \mathrm{Re}\left(
 2z\,\mathrm{Tr}(J S)+z^2\,\mathrm{Tr}(C H S)+z\,\mathrm{Tr}(C E R)
 \right).
 \end{aligned}
```

The norm includes each separation from 1 through $n-1$. The first
energy term accounts for a bond crossing either one of two distinct
links. Interchanging bra and ket conjugates this sum. For all other
bonds, start with the word $C E S$ of length $n-1$ in sites and
replace one $E$ by $H$.
This places the bond away from the links and increases the length
to $n$. After the replacement the separation runs through $1,\ldots,n$.
Separation $n$ gives exactly the previously omitted coincident terms,
since the phase $z^n$ cancels the sign at the seam.

The [balanced contraction](../spin2/scripts/paper_v/trials/twists.jl)
evaluates these recurrences with the same integer balls. The phase
calculation uses Machin's formula and a Taylor remainder on $[0,2\pi]$.
For a discarded pair of sectors it bounds both recurrences by
submultiplication and adds the resulting bounds to the radii.
The energy division requires a strictly positive lower norm.
The four-site regression builds the full vector in a magnetic basis
and measures every bond including the seam.

### Choosing the links

The norm and the energy numerator are quadratic in the real reduced
entries of $Y$. To propose a link, diagonalize the one-site transfers
and form the two matrices in link coordinates. Discard pairs of
modes in which neither absolute eigenvalue clears a cutoff.
For a simple retained eigenpair $(a,v)$ the diagonal energy insertion
is $v^T H v$. A variation of the eigenvector contributes

```math
 \sum_{j:\,a_j\ne a} v_j\frac{v_j^T H v}{a-a_j}.
```

Use these derivatives and finite Fourier sums of the powers above
to propose a generalized eigenvector. The cutoffs, simplicity of
the eigenvalues and accuracy of this gradient are immaterial for
verification, which contracts the rounded link from scratch.

### The spatial step at inverse temperature 32

For this step the single negative insertion suffices. Optimize the
uncharged boundary at inverse temperature 22 and compute the angular
forms and insertion integral at 32. If its negative modulus is at
least $w$ at shift $4.7612463$, then six weights of size at least

```math
 u=\left(w\,\exp\big(32(4.7612463-4.761248)\big)\right)^{160}
```

are present in the incoming trace. For ceiling $A$ and $p=256/160$,
convexity bounds the output by

```math
 \max\big\{6u^p+(A-6u)^p,\ 6(A/6)^p\big\}.
```

This requires no singlet approximation at 32. The two thermal
steps surrounding it use the long periodic singlet and twisted
trial estimates at lengths 160 and 256.

## Relating the hypotheses to the periodic Hamiltonian

The following arguments concern the nonnumerical hypotheses of
[the conditional theorem](../../lean/CertifiedGaps/SpinTwoHeisenberg/Gap.lean).
They are mathematical arguments outside the Lean kernel. The Julia
checks supply the numerical inputs separately.

### Both power sums and the bulk limit

Take $a$ to be the limiting negative energy density as in the bulk
trial. Changing the shift from $\kappa=4.761248$ to $a$ just scales
each spatial operator by $\exp((\kappa-a)t)$ at inverse temperature
$t$. In the ordinary trace the global rotation symmetry identifies
the three half-turn traces. In either direction the four terms in
$4F_a$ are therefore the trace on the invariant subspace multiplied
by four, plus six times the twisted trace on odd magnetic weights.

For the length direction use the two history operators above.
On the odd subspace a perpendicular half turn exchanges positive
and negative magnetic weights and commutes with the twisted kernel.
Every nonzero eigenvalue on this subspace thus has even multiplicity.
Take three copies of the spectrum for positive odd weights and
one copy of the invariant spectrum, replacing eigenvalues by their
absolute values. This countable list gives a single nonnegative
power sum for *every* positive even length, starting with length
two by the Hilbert–Schmidt estimate. For the temperature direction
the identical magnetic pairing holds for the half-turned Hamiltonian.
At fixed length $L$ use the same multiplicities for the weights
$\exp(-9(E+aL)/32)$ of the two finite Hamiltonians. Pad finite lists
by zeros and raise to $N_j$ to obtain $F_a(L,9N_j/32)$.

The twisted Hamiltonian differs from the ordinary one by at most
12 in norm. Thus

```math
 F_a(L,t)\le \frac52\,5^L \exp\big(-t(E_0(L)+aL-12)\big).
```

By definition $E_0(L)/L+a\to0$. On putting $L=N_i$, $t=9N_j/32$
and dividing the logarithm by $N_iN_j$, the upper bound tends to
zero whenever both indices diverge. In particular the maximum
of the two adjacent rates in
[the grid condition](../../lean/CertifiedGaps/ProjectedCriterion/Criterion.lean)
has nonpositive limit superior. Positivity of the trace follows
already from the singlet argument below.

### Detecting the first excitation

Let $L$ be even, $L\ge4$. In magnetic weight zero the minimum
eigenvector is simple and strictly positive in the sublattice
sign convention used for the quintet. A product of singlets
on disjoint even-odd pairs is a singlet and is nonnegative in
that convention, by the coefficients $(-1)^{2-m}/\sqrt5$ of
a spin-two singlet. It has nonzero overlap with the minimum,
which has definite spin by simplicity. Hence the minimum has
spin zero. Every integer-spin multiplet contains a weight-zero
vector, so this is the unique ground state on the whole ring.
It contributes one term to the projected trace. The bulk
argument gives $E_0(L)+aL\le0$.

If there is a second singlet at $E_1(L)$, it supplies the other
ordinary contribution in
[the weight test](../../lean/CertifiedGaps/SpinTwoHeisenberg/TwistBound.lean).
Otherwise choose an eigenstate of energy $E_1(L)$ with magnetic
weight one. Rotate site $j$ about the $z$ axis through either
$+j\pi/L$ at all sites or $-j\pi/L$ at all sites. With the extra
half turn on the closing bond the relative rotations are uniform
modulo $2\pi$. Averaging the two trial energies for the twisted
Hamiltonian cancels the sine terms and multiplies each transverse
bond $D=S^x\otimes S^x+S^y\otimes S^y$ by $\cos(\pi/L)$.
The twisted minimum $e'$ at magnetic weight one satisfies

```math
 e'\le E_1(L)+L(1-\cos(\pi/L))\sqrt{22}.
```

Indeed $D$ is tridiagonal in each fixed-weight basis with zero
diagonal. For absolute weights $0,1,2,3$ the off-diagonal lists
are $(2,3,3,2)$, $(\sqrt6,3,\sqrt6)$, $(\sqrt6,\sqrt6)$ and
$(2)$ respectively. Their norms are $\sqrt{22}$,
$(3+\sqrt{33})/2$, $\sqrt{12}$ and 2, by the three-term determinant
recurrence. Weight four contributes zero.

Finally the twisted translation commutes with the Hamiltonian and
its $L$-th power is the global half turn, acting here as $-1$.
Choose a simultaneous eigenvector at $e'$. Its translation phase
cannot be real since $L$ is even. Complex conjugation in the
magnetic basis preserves magnetic weight and reverses the phase.
A perpendicular half turn reverses magnetic weight. These give
four orthogonal states at $e'$, contributing six times its
Boltzmann weight. This establishes the required alternative at
all positive temperatures independently of the link trials.

## Verifying the spatial trial after one power iteration

At inverse temperatures 15 and 22 approximate the leading singlet by applying
the spatial transfer once to the trial boundary. It is still a singlet.
Its squared norm is the previous second moment. Extend the definition
of $H_k$ by putting three or four physical sites between the auxiliary
ends with unit exchange between neighbors. Then

```math
 y=M_3/M_2,\qquad v=M_4/M_2-y^2 .
```

At 15 use the original boundary for the charged insertions. At 22 use
a smaller one with the same symmetry. The comparisons
only need the singlet and the three charged groups separately.
Use depths 24 and 26 respectively, subtracting the depth divided by
the inverse temperature from a proposed leading eigenvalue to set
the cutoff in each auxiliary problem.
The power iteration requires much larger auxiliary problems than
the insertion integrals. We use the
[angular basis and split](../spin2/scripts/paper_v/transfer/schur.jl)
of the sibling code and check the large sparse spectra in Julia.

### Free halves

Grow each end by one or two spins, so the two halves have nearly equal
length. Couple the new spin to the total angular momentum of its half.
On coupling spins $i,2$ to $j$ the exchange of a reduced vector at the
old end with the new spin has the scalar coefficient
$-\sqrt{30}$ times the signed square root in $\mathrm{dotcoef}$
for the negative Hamiltonian. For the new end use the reduced
matrix of the spin on the new site, with reduced element $\sqrt{30}$
before recoupling. This gives the `growhalf` rules by the
same recoupling formula as for the two-site construction.
Finally couple both halves to spin $J$ and insert the bond between
the two central physical sites. Every sector is counted $2J+1$ times.

Let $A$ be the resulting dyadic matrix of the negative Hamiltonian
without the energy shift. Each angular product before applying any
boundary amplitude is evaluated by an integer square root of the
signed square, truncated to 100 fractional bits. The largest possible
boundary factor is 128. Final rounding to 46 fractional bits therefore
costs less than $2^{-46}$ per term including the square root error.
At a given row there are at most 64 choices for the first coupling
on each side and at most three changes of coupled spin for the
second. The central bond has at most nine choices. Thus a row
sum bound $2^{-36}$ covers the full operator error. The same
allowance applies to each isolated half. The dyadic conversion
checks symmetry, 53-bit entries, row sums below 256 and no more
than 256 entries in a row.

Write $D$ for the free sum of the half energies, computed in
orthonormalized half eigenbases with computed eigenvalues.
The retained-eigenspace estimate above is used on the complete
basis for each half, requiring both the eigenbasis error in
the Hamiltonian and the Gram defect below $10^{-8}$.
Consequently

```math
 A\ \preceq\ D+(6+3\cdot10^{-8})I.
```

Indeed the central interaction has norm six. The two half residuals
and all dyadic matrix errors fit in the additional allowance. Given
a binary64 cutoff $b$, at most as many eigenvalues of $A$ can
exceed $b-1$ as there are free pairs with computed
$d=x+y+6-b>-1.00001$. This is the count in `splitbasis`,
where $x,y$ denote the two half eigenvalues. The numerical slack
also covers forming $d$ with $|x|,|y|,|b|\le256$.

### A positive shift on a small subspace

In the orthonormalized product basis, adding diagonal entries
$\max(0,d+0.3)$ makes $bI-A$ bounded below by
$(0.3-3\cdot10^{-8})I$. Store only pairs with computed
$d+0.3>10^{-7}$. Form the corresponding rows $Y$ from the
*computed* tensor products multiplied by $\sqrt{d+0.3}$.

Here is an error budget for this substitution.

* The scalar error in evaluating $d+0.3$ is below $10^{-12}$.
  Dropping the small pairs costs at most $1.01\cdot10^{-7}$
  in operator norm. The retained diagonal entries are below 32.
* Each half basis differs in operator norm from its polar factor
  by at most $10^{-8}$. For the tensor product use $3\cdot10^{-8}$,
  also after row selection. Hence the error in the positive update
  from this change of basis is at most
  $32(2+3\cdot10^{-8})\,3\cdot10^{-8}$.
* Square root and product rounding add at most $10^{-12}$ in
  Frobenius norm to $Y$. Indeed there are at most 400 rows of norm
  below six with three roundings per entry. Gradual underflow is
  negligible with at most 400000 columns.
  This changes the update by less than $2\cdot10^{-11}$.

Thus for arbitrary proposed eigenvectors stored as rows of $V$,

```math
 P=bI-A+Y^\top Y+4V^\top V \succeq 0.299 I .
```

When $Y$ has no rows, no solve or retained eigenvectors are needed.
Otherwise it suffices to check $\lambda_{\max}(YP^{-1}Y^\top)<1$.
Indeed $P-Y^\top Y$ is then positive definite, and restriction to
the orthogonal complement of the rows of $V$ proves the desired
compression bound $A\preceq b I$ on that subspace.

### Checking the Schur complement

Use conjugate gradients to propose $X$ and set $Z=XP-Y$. The identity

```math
 YP^{-1}Y^\top = XY^\top-XZ^\top+ZP^{-1}Z^\top
```

bounds the last term by $\lVert Z\rVert_F^2/0.299$. The first two
terms together are symmetric. Symmetrize their computed difference
and use the shared verified eigensolver on this small matrix.

With $n$ columns and $h$ rows of $Y$, let $x,y,z,c$ be upper
Frobenius bounds on $X,Y,\widehat Z,V$ respectively. The residual
error is bounded by

```math
 e=\gamma_{2n+2h+1000}
 \left((|b|+256+y^2+4c^2)x+y\right)+2^{-800}.
```

Use the column and row sum bounds for the sparse product with $|A|$
and Frobenius bounds for the two low-rank updates. The index covers
the two products in each update, the sparse accumulation and
subtractions, since $V$ has at most 80 rows. The symmetrized
matrix then needs an additional allowance
$\gamma_{n+8}x(y+z)+xe+2^{-800}$. For the last term use
$(z+e)^2/0.299$. The absolute floors cover gradual underflow with
all four norms bounded by $10^6$ and the dimensions above.

Finally use the retained-subspace residual estimate and include
the angular error. Before applying the resulting exponential error
factor, discarded mass in each spin block is bounded above by

```math
 e^{\beta b}\left(\mathrm{count}+ n e^{-\beta}\right),
```

by interlacing of the complementary compression with $A$ and the
free-pair count above. This test needs neither a lower bound on
the gaps between retained eigenvalues nor convergence of the
linear solves.

## From projected traces to an ordinary seed

This section gives a separate continuation of the finite calculation.
It uses two different bounds on adjacent edges of the grid in
[the projected comparison](../../lean/CertifiedGaps/ProjectedCriterion/Comparison.lean).
It also recovers **ordinary** partition functions. The comparison
below is a paper argument with rational inequalities checked by
[ProjectedGap.jl](src/ProjectedGap.jl). It is outside Lean.

### Two upper bounds per scale

Use $F=F_a$ with the bulk shift. The shift is unknown but any
upper bound on $F_\kappa(L,t)$ may be multiplied by
$\exp(-Lt(4.761248205-\kappa))$ to bound $F(L,t)$.
Take the following grid and envelopes, indexing from zero.

| $j$ | $x_j$ | $t_j$ | $U_j-1$ | $V_j-1$ |
|---:|---:|---:|---:|---:|
| 0 | 256 | 60 | 0.068 | 0.0437 |
| 1 | 384 | 100 | 0.03528273 | 0.02999133 |
| 2 | 576 | 150 | 0.01659853 | 0.01364758 |
| 3 | 864 | 225 | 0.005089451 | 0.003936073 |
| 4 | 1296 | 337.5 | 0.0008335411 | 0.000579653 |
| 5 | 1944 | 506.25 | 0.00005437692 | 0.00003181382 |
| 6 | 2916 | 759.375 | 0.0000009036189 | 0.0000004049793 |
| 7 | 4374 | 1139.0625 | 0.0000000025 | 0.0000000025 |

From index seven onward double both coordinates at each step.
Set $w=1/40000000$ and $U_{7+k}=V_{7+k}=1+w^{2^k}/10$.
The two claims to prove at every scale are

```math
 F(x_{j+1},t_j) \le U_j^{x_{j+1}/x_j},
 \qquad F(x_j,t_{j+1}) \le V_j^{t_{j+1}/t_j}.
```

At index zero use the two thermal comparisons from inverse temperature
32 at length 256, recomputing the output for 60 and 100 with the same
verified trials as for 72. Check $F(256,60)\le U_0$ and
$F(256,100)^3\le V_0^5$. The spatial power sum gives the first
claim by monotonicity of the sequence norms. The second follows
directly. Keeping this second, smaller starting bound matters even for
the first orientation.

### Excluding a maximum

At each of the two edge points divide the log of the trace by the
product of the two coordinates, and subtract $\log U_j/(x_jt_j)$
or $\log V_j/(x_jt_j)$ respectively. If either claim fails, the
positive maximum $\mu$ of these differences is attained, by the
bulk limit proved above. It cannot be at index zero.

Put $G(x,t)=F(x,t)\exp(-\mu x t)$. Both power sum representations
remain valid by scaling their weights. Both claimed bounds now hold
for $G$, with equality at the maximum. Suppose equality occurs in
the first orientation, at $(x_{j+1},t_j)$. Use the thermal power sum
at length $x_{j+1}$. Write $z_i$ for the individual contributions to
$G(x_{j+1},t_{j-1})$. Put $p=t_j/t_{j-1}$ and $r=x_{j+1}/x_j$.
Then

```math
 \begin{aligned}
 \sum_i z_i
 &\le U_{j-1}^{x_{j+1}/x_{j-1}} = H,\\
 z_i &\le V_{j+1}^{t_{j-1}/t_{j+1}} = c,\\
 \sum_i z_i^p &= U_j^r.
 \end{aligned}
```

Indeed, the first inequality starts at $(x_j,t_{j-1})$ and uses the
spatial power sum to increase length. For the second, the single
term $z_i^{t_{j+2}/t_{j-1}}$ is bounded by the **whole** trace at
$(x_{j+1},t_{j+2})$, where the opposite orientation applies.
For a maximum in the second orientation, interchange $x,t$ and $U,V$
throughout, using the other power sum. The history spectrum may be
countably infinite. The same convexity bound applies to each partial
sum and passes to the limit.

If $c\le H<2c$, moving mass to a largest entry up to its cap yields
$\sum_i z_i^p\le c^p+(H-c)^p$. For indices 1 through 7
`crossing` computes upper bounds on **both** $H$ and $c$ with
denominator $10^{22}$. It checks the ordering for these enlarged
constraints and verifies that the resulting bound is strictly less
than $U_j^r$, in both orientations. The rational power routine uses
integer comparisons, with one grid unit subtracted from the rounded
upper bound for the right side.

For $j\ge8$ let $s=w^{2^{j-8}}$. Now $p=r=2$,
$H=(1+s/10)^4$, $c=(1+s^4/10)^{1/4}$, and $U_j=1+s^2/10$.
Here $1\le c\le 1+s^4/40<H<2c$. The binomial expansion gives
$H-1<0.401s$ by checking at $s=w$. Therefore

```math
 c^2+(H-c)^2 \le 1+s^4/20+(0.401s)^2 < (1+s^2/10)^2.
```

This excludes the maximum. In particular at any even length
$L\ge x_{j+1}$ the spatial power sum gives $F(L,t_j)\le U_j^{L/x_j}$.

### Restoring the spin-one multiplets

Write $Z_a(L,t)=\exp(-aLt)Z_L(t)$ for the shifted ordinary trace.
For even $L\ge4$ we have

```math
 1\le Z_a(L,t)\le 1+\max(7,2\exp(24t/L))\,(F(L,t)-1).
```

To see this, split the ordinary trace into spins. Each spin $s$ has
$(2s+1+3(-1)^s)/4$ states invariant under the coordinate half turns.
Except for spin one this dimension is at least $(2s+1)/7$. For the
ground singlet only the excess over one needs to be counted. It is
nonnegative since $E_0(L)+aL\le0$.

For spin one, choose an orthonormal energy basis at magnetic weight
one, one vector from each multiplet. The two rotations of
[the excitation test](#detecting-the-first-excitation) send this
family to two orthonormal families at the same magnetic weight.
Let $H'$ be the twisted Hamiltonian. For either sign, the sum of
the expectations of $\exp(-t(H'+aL))$ on that family is bounded
above by the twisted odd trace. Apply Jensen's inequality to the
spectral measure of each rotated vector and again to the two signs.
The average energy of the two vectors from energy $E$ is at most
$E+24/L$. Thus the twisted odd trace dominates the sum over spin-one
multiplets of $\exp(-t(E+24/L+aL))$. The full spin-one contribution
counts each multiplet three times, while the twisted term in $F$
has coefficient $3/2$. This gives the factor $2\exp(24t/L)$.
The argument uses orthogonality within each family only.

### The two purities

Take $n=2x_{11}=139968$, $b=t_{11}=18225$, and $z=w^{16}$.
The projected bounds at $(n,b),(2n,b),(2n,2b)$ are respectively
$(1+z/10)^2,(1+z/10)^4,(1+z^2/10)^2$.
Applying the preceding inequality and $\log(1+y)\le y$ gives

```math
 \begin{aligned}
 0&\le\log Z_a(n,b)\le 10z,\\
 0&\le\log Z_a(2n,b)\le 10z,\\
 0&\le\log Z_a(2n,2b)\le 10z^2.
 \end{aligned}
```

The same shift cancels in both ratios. Each purity is at least
$\exp(-20z)\ge1-20z$. The checker applies the core's 48-step
`certified_gap_bound` with these two exact defects and requires
the lower endpoint to exceed $3/200$. This last part is the
ordinary spacetime bootstrap on all even rings of length at least $n$.
No ring of that size needs to be represented on the computer.

### Extending to shorter even rings

We use the optional transverse improvement in
[the scalar continuation](../spin2/scripts/paper_v/scalar/continuation.jl).
The transverse chain with bonds $D$ is reflection positive by
keeping just the first two generators in the Cartesian basis.
By the same sequence norm argument as for the bulk energy, its
ground energy per site at even length $L\ge4$ is at least the
four-site value. On four sites the Hamiltonian is the transverse
coupling of the two sublattice spins $j,k$, each between zero and
four. In total magnetic weight $m$ its diagonal is zero and
the square of the matrix element from $(u,v)$ to $(u+1,v-1)$,
where $v=m-u$, is

```math
 (j-u)(j+u+1)(k+v)(k-v+1)/4.
```

The exact tridiagonal determinant recurrence in `transverse`
checks all leading minors after addition of $17.27I$.
In the rotation argument the energy increase is bounded by
$-(1-\cos(\pi/L))$ times the transverse ground energy. Hence the
cost is bounded by $K/L$ with $K=64/3$, using
$(22/7)^2 17.27/8<K$. Here the bound is on the **sum** of the
transverse bonds, so it applies to the uniform rotation on the ring.

Put $g=3/200$. If the gap is at most $g$, the spectral weights
above require either $F(L,t)-1\ge e^{-tg}$ for every $t>0$
or $F(L,t)-1\ge 6e^{-t(g+K/L)}$ for every $t>0$.
On $2x_j\le L\le4x_j$ put $d=L/x_j$. Check

```math
 U_j^4-1 < e^{-t_j g},\qquad
 (U_j^d-1)e^{t_j K/(d x_j)} < 6e^{-t_j g}\quad (d=2,4).
```

Only the endpoints are needed in the second test. For $A>1$ and
$B>0$ the derivative of the logarithm of $(A^d-1)e^{B/d}$ has
the sign of $d^2\log(A)/(1-A^{-d})-B$. This is increasing since
$2(e^y-1)>y$ for $y=d\log A>0$. Thus the maximum is at an endpoint.
The windows for indices zero through ten have no gaps and reach $n$.
At indices seven through ten use powers of the exponential bound
at index seven, since $t_j/x_j$ is fixed there.

Finally, on $320\le L\le512$ use $F(256,60)\le1.068$ for the
singlet test and $F(256,32)\le1.338$ for the charged test.
The same endpoint argument applies at $d=5/4,2$. The rational tests
in `windows` use the exponential and power enclosures in
[arithmetic.jl](../spin2/scripts/paper_v/scalar/arithmetic.jl).
