# The auxiliary heat traces for a trial with one additional physical site on
# either side of the transfer. Reuse the sibling's angular reduction and
# Schur split. Every spectral and linear solve below is checked a posteriori.
using CertifiedGaps.VerifiedSpectra: verified_eigen
using SparseArrays: nzrange

struct AuxiliarySolver end

function R.solve(::AuxiliarySolver, A, small; maxrow = 512)
    @assert small && size(A, 1) <= 400
    w, U = eigen!(Symmetric(Matrix(A)))
    @assert maximum(abs, w) < 256
    v = enclose(SparseMatrixCSC{Float64,Int}(A), U, w, 0.0)
    @assert max(v.error, v.eta) <= 1//10^8
    return (; w, V = U')
end

# Y has one row per retained pair in the free two-half spectrum.
# A row is supported on just one product of angular spaces. Group
# equal supports so the Schur products can use dense matrix blocks.
function split_arrays(sp)
    (; starts, offsets, Y) = sp
    pieces = Tuple{Int,Int,Matrix{Float64}}[]
    i = 1
    while i <= length(starts)
        c = starts[i]
        n = offsets[i+1]-offsets[i]
        j = i+1
        while j <= length(starts) && starts[j] == c
            @assert offsets[j+1]-offsets[j] == n
            j += 1
        end
        a = reshape(Y[(offsets[i]+1):offsets[j]], n, j-i)
        push!(pieces, (i, c+1, a))
        i = j
    end
    return pieces
end

function add_split!(X, parts, scale)
    for (i, c, a) in parts
        m, r = size(a)
        @views X[i:(i+r-1), c:(c+m-1)] .+= scale .* a'
    end
    return X
end

function overlap(X, parts)
    h = size(X, 1)
    G = zeros(h, h)
    for (i, c, a) in parts
        m, r = size(a)
        mul!(view(G, :, i:(i+r-1)), view(X, :, c:(c+m-1)), a)
    end
    return G
end

# Compute X P for P = b I - A + Y'Y + 4 V'V. The rows of V are the Ritz vectors.
function schur_product!(Z, A, V, parts, b, X)
    h, n = size(X)
    @inbounds for j in 1:n
        @simd for i in 1:h
            Z[i, j] = b*X[i, j]
        end
        for p in nzrange(A, j)
            k, a = A.rowval[p], A.nzval[p]
            @simd for i in 1:h
                Z[i, j] -= a*X[i, k]
            end
        end
    end
    G = overlap(X, parts)
    for (i, c, a) in parts
        m, r = size(a)
        mul!(view(Z, :, c:(c+m-1)), view(G, :, i:(i+r-1)), a', 1.0, 1.0)
    end
    isempty(V) || mul!(Z, X*V', V, 4.0, 1.0)
    return Z
end

function row_inner(X, Y)
    h, n = size(X)
    a = zeros(h)
    @inbounds for j in 1:n
        @simd for i in 1:h
            a[i] += X[i, j]*Y[i, j]
        end
    end
    return a
end

# Conjugate gradients with independent right-hand sides. Convergence
# affects whether the later Schur inequality passes, never its validity.
function propose_schur(A, V, parts, b, h)
    n = size(A, 1)
    X = zeros(h, n)
    D = add_split!(zero(X), parts, 1.0)
    U = copy(D)
    Z = zero(D)
    g = row_inner(U, U)
    # Avoid capturing the reassigned g in a comprehension. The inner
    # products can involve more than 25 million components per step.
    for _ in 1:68
        schur_product!(Z, A, V, parts, b, D)
        u = row_inner(Z, D)
        a = ifelse.(iszero.(g), 0.0, g ./ u)
        @inbounds for col in 1:n
            @simd for i in 1:h
                X[i, col] += a[i]*D[i, col]
                U[i, col] -= a[i]*Z[i, col]
            end
        end
        d = row_inner(U, U)
        sum(d) < 1e-6 && break
        p = ifelse.(iszero.(g), 0.0, d ./ g)
        @inbounds for col in 1:n
            @simd for i in 1:h
                D[i, col] = U[i, col]+p[i]*D[i, col]
            end
        end
        g = d
    end
    return X
end

# Y inv(P) Y' = X Y' - X Z' + Z inv(P) Z' for Z = X P - Y.
function verify_schur(A, V, parts, b, X, y)
    h, n = size(X)
    Z = schur_product!(similar(X), A, V, parts, b, X)
    add_split!(Z, parts, -1.0)
    a, r, c = _fnorm(X), _fnorm(Z), _fnorm(V)
    @assert max(a, r, c, y) < 10^6
    # The sparse row and column sums are bounded by 256 in R.dyadic.
    tiny = big(1)//big(2)^800
    g = _gamma(2n+2h+1000)
    err = g*((abs(RationalBig(b))+256+y*y+4c*c)*a+y)+tiny
    T = overlap(X, parts)-X*Z'
    H = (T+T')/2
    te = _gamma(n+8)*a*(y+r)+a*err+tiny
    M = verified_eigen(H)
    cap = RationalBig(last(M.values))+M.radius+te+(r+err)^2/(299//1000)
    @assert cap < 1
    return cap
end

function retained(W, cut, split)
    h, n = length(split.starts), W.n
    @assert 0 < n <= 400000 && h <= 400
    @assert n*h <= 40000000
    h == 0 && return Float64[], ANGULAR_ERROR
    A = R.jointmatrix(W)
    w, V, _ = R.partial(A, cut, false)
    @assert length(w) <= 80 && all(isfinite, V) && all(isfinite, w)
    e, eta = residual(A, Matrix(V'), w)
    rad = 2*e/_sqrt_down(1-eta)+ANGULAR_ERROR
    @assert rad <= 1//10^8
    parts = split_arrays(split)
    y = _fnorm(split.Y)
    X = propose_schur(A, V, parts, cut, h)
    verify_schur(A, V, parts, cut, X, y)
    return w, rad
end

function extended_trace(L, D, beta, depth)
    k = L.edges+D.edges
    top = last(first(R.proposal(R.jointmatrix(R.joint(L, D, 0)), 1)))
    cut = top-depth/beta
    @assert isfinite(cut) && abs(cut) <= 256
    c = interval(top)
    z = interval(0.0)
    count = 0
    for J in 0:(maximum(keys(L.ms))+maximum(keys(D.ms)))
        W = R.joint(L, D, J)
        W.n == 0 && continue
        sp = R.splitbasis(W, cut, 0.3)
        if !isempty(sp.starts)
            println("Sites ", k, " spin ", J, " dimension ", W.n,
                    " Schur rank ", length(sp.starts))
            flush(stdout)
            GC.gc()
        end
        w, rad = retained(W, cut, sp)
        r = sup(to_interval(rad))
        y = sum((exp(beta*(interval(v)-c)) for v in w); init = interval(0.0))
        # Above cut-1 there are at most sp.count eigenvalues even before
        # subtracting the retained modes. All omitted modes lie below cut.
        x = exp(beta*(interval(cut)-c))*(sp.count+W.n*exp(interval(-beta)))
        z += W.deg*(y+interval(0.0, sup(x)))*exp(beta*interval(-r, r))
        count += W.deg*W.n
    end
    @assert count == L.D*D.D
    return log(z)+beta*(c-to_interval(EXACT_SHIFT*k))
end

"""Check the transfer moments after one unnormalized power iteration."""
function krylov_moments(s, q, T, beta; depth = 26)
    @assert 1 <= beta <= 48 && 1 <= length(s) == length(q) <= 64
    @assert !get_zero_subnormals() && rounding(Float64) == RoundNearest
    U = R.initialhalf((; spins = s, q, T, beta))
    B = R.growhalf(AuxiliarySolver(), U)
    C = R.growhalf(AuxiliarySolver(), B)
    u, v, w = (extended_trace(L, D, beta, depth) for (L, D) in ((B, B), (B, C), (C, C)))
    y = exp(v-u)
    return (; rayleigh = y, variance = exp(w-u)-y^2)
end
