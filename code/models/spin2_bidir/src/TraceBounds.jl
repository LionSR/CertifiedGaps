# A posteriori heat-trace bounds for the auxiliary spin problem.
# The eigensolver and Cholesky solver only propose Float64 matrices.
using CertifiedGaps.VerifiedSpectra: _gamma, _fnorm, _sqrt_up, _sqrt_down, TINY
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.Recurrence: to_interval
using IntervalArithmetic: interval, inf, sup
using SparseArrays: SparseMatrixCSC

const EXACT_SHIFT = 47612463//10000000
const ANGULAR_ERROR = big(1)//(big(2)^36)

# A has already been checked for symmetry, so its column counts and norms
# control the sparse row products as well.
function residual(A, V, w)
    n, r = size(V)
    r == 0 && return (zero(RationalBig), zero(RationalBig))
    R = A*V - V .* transpose(w)
    G = V'*V - I
    m = maximum(diff(A.colptr))
    v = _fnorm(V)
    normA = maximum(sum(abs, A; dims = 1))
    @assert isfinite(normA)
    a = (RationalBig(normA)+m*TINY)/(1-_gamma(m+1))
    l = RationalBig(maximum(abs, w))
    err = _fnorm(R)+_gamma(m+6)*(a+l)*v+n*r*(m+6)*TINY
    eta = _fnorm(G)+_gamma(n+4)*(v^2+r)+r*r*(n+4)*TINY
    eta < 1//4 || error("trial vectors fail the Gram test")
    return err, eta
end

# On the orthogonal complement of V, the positive update drops out. Verify
# a square root by recomputing the residual, without assuming the factorization
# is backward stable or that the proposed factor has positive diagonal.
function complement(A, V, cut)
    n, r = size(V)
    @assert isfinite(cut)
    function shifted!()
        P = -Matrix(A)
        for i in 1:n
            P[i, i] += cut
        end
        r == 0 || BLAS.syrk!('L', 'N', 64.0, V, 1.0, P)
        return P
    end
    F = shifted!()
    cholesky!(Symmetric(F, :L))
    tril!(F)
    P = shifted!()
    BLAS.syrk!('L', 'N', -1.0, F, 1.0, P)
    e = _fnorm(Matrix(Symmetric(P, :L)))
    g = n+r+10
    sizebound = _fnorm(A.nzval)+abs(RationalBig(cut))*_sqrt_up(RationalBig(n))
    radius = e+_gamma(g)*(sizebound+64*_fnorm(V)^2+_fnorm(F)^2)+n*n*g*TINY
    return RationalBig(cut)+radius
end

# Compare with the orthogonal sum of diag(w) and the true compression of A
# to the complementary subspace. This does not require the eigenvalues in
# either block to be simple, ordered or separated from the other block.
function enclose(A::SparseMatrixCSC{Float64,Int}, V::Matrix{Float64},
                 w::Vector{Float64}, cut::Float64)
    n, r = size(V)
    @assert size(A) == (n, n) && r == length(w) && 0 <= r <= n <= 10000
    @assert issymmetric(A) && all(isfinite, A.nzval) && all(isfinite, V) && all(isfinite, w)
    e, eta = residual(A, V, w)
    cap = r == n ? nothing : complement(A, V, cut)
    error = (r == n ? 1 : 2)*e/_sqrt_down(1-eta)
    return (; w, error, eta, cap, omitted = n-r)
end

function heat(spectrum, beta, shift; matrix_error = ANGULAR_ERROR)
    (; w, error, cap, omitted) = spectrum
    @assert beta isa Int && 1 <= beta <= 48 && matrix_error >= 0
    z = interval(0.0)
    for x in w
        z += exp(beta*(interval(x)-shift))
    end
    if omitted > 0
        tail = omitted*exp(beta*(to_interval(cap)-shift))
        z += interval(0.0, sup(tail))
    end
    r = sup(to_interval(error+matrix_error))
    return z*exp(beta*interval(-r, r))
end

function select(A, cut)
    if isnothing(cut) || size(A, 1) < 400
        w, V = eigen!(Symmetric(Matrix(A)); alg = LinearAlgebra.DivideAndConquer())
        return w, V, 0.0
    end
    # The slack only affects the tail allowance. Near-threshold eigenvalues
    # left out by the solver cannot invalidate the checked complement bound.
    w, V = eigen!(Symmetric(Matrix(A)), cut, Inf)
    return w, V, cut+0.001
end

function bounded_moment(b, k, beta; depth = 36.0, report = nothing)
    (; s, t, q) = b
    z = interval(0.0)
    anchor = nothing
    count = 0
    for T in sectors(s, k)
        A = R.matrix(T, T, t; q)
        cut = isnothing(anchor) || k < 2 ? nothing : anchor-depth/beta
        w, V, threshold = select(A, cut)
        v = enclose(A, V, w, threshold)
        isnothing(report) || report(T, v)
        isnothing(anchor) && (anchor = maximum(w))
        z += (2T.J+1)*heat(v, beta, interval(anchor))
        count += (2T.J+1)*T.n
    end
    count == sum(2s .+ 1)^2*5^k || error("incomplete decomposition")
    return log(z)+beta*(interval(anchor)-k*to_interval(EXACT_SHIFT))
end

"""
Enclose auxiliary heat trace ratios for one dyadic trial, in the spatial shift
of Paper V. This does not verify the charged modes or imply a physical gap.
"""
function bounded_moments(s::Vector{Int}, q::Vector{Int}, T::Vector{Int}, beta::Int;
                         report = nothing)
    @assert 1 <= beta <= 48 && 1 <= length(s) == length(q) <= 64
    @assert all(j -> 0 <= j <= 8, s) && sum(2s .+ 1) <= 210
    @assert all(y -> -(128<<42) < y < (128<<42), q)
    b = (; s, q, t = R.tensors(s, 1, T))
    a, y, z = (bounded_moment(b, k, beta; report) for k in 0:2)
    return (; rayleigh = exp(y-a), variance = exp(z-a)-exp(2*(y-a)))
end
