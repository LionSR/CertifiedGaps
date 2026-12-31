# Spatial trials from a compressed half chain

The physical interaction is the unit-exchange spin-2 Heisenberg bond. The
quantities below concern the spatial axis of the
[projected trace](../spin2/METHOD.md#paper-v-projected-trace).
They do not give seed bounds by themselves.

## Which finite matrices are needed?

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
