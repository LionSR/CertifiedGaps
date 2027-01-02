"""Spectral enclosures for the long periodic spin-two trial."""
module Long

using LinearAlgebra, JSON3, SHA
using ..Pilot: Bulk, Scalar, read_result, write_result, study_metadata
using ..Pilot: verify_model_metadata, ROOT, DIRS, FILES
using CertifiedGaps.VerifiedSpectra: _gamma, _fnorm, _sqrt_up, TINY
const R = Bulk.R
const Q = Scalar.Q
const D = 686
const FORMAT = "spin-2 long moments v1"
const MATRIX_ERROR = 2e-10

function letters(t)
    (; m, A) = Bulk.unpack(t)
    @assert m == R.mult
    X = zeros(sum(m), sum(m))
    for (i, j) in Bulk.blocks(6)
        _, n = R.raw(i, j, 2)
        d = BigInt.(Matrix(A[i, j]))
        # The trial for this step is a separate dyadic rounding in the
        # normalized basis. Choose nearest integers with ties toward zero.
        u = n / Q((Bulk.SCALE >> 51)^2)
        function nearest(y)
            a = y*y*u
            b = isqrt(fld(numerator(a), denominator(a)))
            return sign(y)*(b+Int(4a > (2b+1)^2))
        end
        z = nearest.(d)
        @assert maximum(abs, z) < big(2)^51
        B = Float64.(z) .* 2.0^-51
        X[R.indices(i), R.indices(j)] = B
        X[R.indices(j), R.indices(i)] = R.parity(i+j)*B'
    end
    return X
end

function parts(X)
    A = Dict((i, j) => R.Block(X[R.indices(i), R.indices(j)]) for i in 0:6
             for j in 0:6 if 2 in R.spins(i, j))
    B, E = R.triples(X)
    return ([(2, A, A)], B, [(s, a, a) for (s, a, _) in B], E)
end

# Orthonormal coordinates for transpose parity. Each column describes
# either one diagonal coefficient or a signed pair of coefficients.
function indices(meta)
    return [(Int(i), Int(k), Int(a)+1-R.start[i+1], Int(b)+1-R.start[k+1], Int(z))
            for (i, k, a, b, z) in eachcol(meta)]
end

function matrix(q, meta, X)
    G = zeros(7, 7, 7, 7)
    for i in 0:6, k in 0:6, j in 0:6, l in 0:6
        q in R.spins(i, k) && q in R.spins(j, l) || continue
        2 in R.spins(i, j) && 2 in R.spins(k, l) || continue
        G[i+1, k+1, j+1, l+1] = Float64(R.channel(i, k, j, l, 2, q))
    end
    @assert maximum(abs, G) <= 4
    n = size(meta, 2)
    @assert 1 <= n <= 6500 && maximum(abs, X) <= 1
    M = Matrix{Float64}(undef, n, n)
    for t in 1:n
        j, l, c, d, w = meta[:, t]
        for r in t:n
            i, k, a, b, z = ntuple(h -> meta[h, r], 5)
            y = G[i+1, k+1, j+1, l+1]*X[a+1, c+1]*X[b+1, d+1]
            y += w*G[i+1, k+1, l+1, j+1]*X[a+1, d+1]*X[b+1, c+1]
            if iszero(z) != iszero(w)
                y *= iszero(z) ? sqrt(0.5) : sqrt(2.0)
            end
            M[r, t] = M[t, r] = y
        end
    end
    return M
end

# On the complement of the proposed columns the update vanishes.
# We use one sign at a time so that each eigenvalue count is checked.
function cap(M, V, cut, s)
    n, r = size(V)
    function shifted!()
        P = (-s)*M
        for i in 1:n
            P[i, i] += cut
        end
        r == 0 || BLAS.syrk!('L', 'N', 2.0, V, 1.0, P)
        return P
    end
    F = shifted!()
    cholesky!(Symmetric(F, :L))
    tril!(F)
    P = shifted!()
    BLAS.syrk!('L', 'N', -1.0, F, 1.0, P)
    tril!(P)
    g = n+r+10
    sizebound = _fnorm(M)+Q(cut)*_sqrt_up(Q(n))
    radius = 2*_fnorm(P)+_gamma(g)*(sizebound+2*_fnorm(V)^2+_fnorm(F)^2)+n*n*g*TINY
    @assert radius+Q(MATRIX_ERROR) < 1//10^6
end

function roots(M, q)
    n = size(M, 1)
    count = (42, 68, 68, 54, 38, 29, 20, 12, 9, 8, 6, 4, 4)[q+1]
    z, V = n < 128 ? eigen(Symmetric(M)) : R.proposal(M, count, :LM)
    xs = sort!([0.63; 0.66; filter(t -> 0.63 < t < 0.66, abs.(z))])
    _, j = findmax(diff(xs))
    cut = (xs[j]+xs[j+1])/2
    ids = findall(t -> abs(t) > cut, z)
    z, V = z[ids], V[:, ids]
    @assert length(z) <= 80 && all(t -> abs(t) < 1.001, z)
    for s in (-1, 1)
        cap(M, V[:, s .* z .> 0], cut, s)
    end
    return cut+2e-6, z, V
end

function expand(meta, V, keys)
    r = size(V, 2)
    blocks = Dict((i, k) => zeros(R.mult[i+1], R.mult[k+1], r) for (i, k) in keys)
    for (row, (i, k, a, b, z)) in enumerate(indices(meta)), h in 1:r
        x = V[row, h]
        if iszero(z)
            blocks[i, k][a, b, h] = x
        else
            blocks[i, k][a, b, h] = sqrt(0.5)*x
            blocks[k, i][b, a, h] = z*sqrt(0.5)*x
        end
    end
    return blocks
end

function compress(meta, blocks, r)
    V = zeros(size(meta, 2), r)
    for (row, (i, k, a, b, z)) in enumerate(indices(meta)), h in 1:r
        v = blocks[i, k][a, b, h]
        V[row, h] = iszero(z) ? v : sqrt(0.5)*(v+z*blocks[k, i][b, a, h])
    end
    return V
end

# Propagate a Frobenius error for each spin block of the operator.
# This gives small dot products even when the sector has thousands of rows.
function action(q, meta, V, terms)
    @assert 1 <= length(terms) <= 25
    keys = [(i, k) for i in 0:6 for k in 0:6 if q in R.spins(i, k)]
    X = expand(meta, V, keys)
    Y = Dict(k => zero(X[k]) for k in keys)
    weights = Dict(k => zeros(2) for k in Iterators.product(keys, keys))
    r = size(V, 2)
    tmp = zeros(40, 40)
    for (s, A, B) in terms
        left = Dict(k => Float64.(a.x) for (k, a) in A)
        right = Dict(k => Float64.(b.x) for (k, b) in B)
        for (i, k) in keys, (j, l) in keys
            haskey(A, (i, j)) && haskey(B, (k, l)) || continue
            a, b = A[i, j], B[k, l]
            w = Float64(R.channel(i, k, j, l, s, q))
            @assert max(a.f, b.f, abs(w)) < 100
            mag = (a.f+a.r)*(b.f+b.r)
            v = weights[(i, k), (j, l)]
            v[1] += (abs(w)+3e-19)*mag
            v[2] += 3e-19*mag+abs(w)*((a.f+a.r)*b.r+a.r*b.f)
            iszero(w) && continue
            L, H = left[i, j], right[k, l]
            block = view(tmp, axes(L, 1), axes(H, 2))
            x, y = X[j, l], Y[i, k]
            for h in 1:r
                @views mul!(block, L, x[:, :, h])
                @views mul!(y[:, :, h], block, H', w, 1.0)
            end
        end
    end
    f, e = (1.001*sqrt(sum(v[h]^2 for v in values(weights)))+1e-90 for h in 1:2)
    # Two matrix products, expansion, projection and accumulation.
    cost = 120+2length(terms)*length(keys)
    rad = 1.001*(e+Float64(_gamma(cost))*f)+1e-90
    return (; result = compress(meta, Y, r), f, rad)
end

# Find a distinct eigenvalue outside the verified complement for each
# column. The sign counts then leave no room for any additional modes.
function isolated(V, z, cut, T)
    n, k = size(V)
    return map(1:k) do i
        x = z[i]
        v = BigFloat.(V[:, i])
        vn = Float64(abs(norm(v)-1))+1e-19
        rho = 1.01*(R.fm(BigFloat.(T.result[:, i])-x*v)+T.rad+1e-18)
        gap = minimum((abs(x-z[j]) for j in 1:k if j != i); init = abs(x)-cut)-2e-9
        ev = 1.01*(vn+1.42*rho/gap)+1e-18
        @assert vn < 1e-8 && rho < 9.99e-10 && gap > 1e-8 && ev < 1e-4
        return (; rho, ev, gap)
    end
end

function evaluate(q, meta, M, parts, cut, z, V)
    n = size(meta, 2)
    B, C, E = (action(q, meta, V, parts[i]) for i in 2:4)
    norms = [B.f, C.f, E.f]
    isempty(z) && return (; n, cut, modes = [], norms)
    T = action(q, meta, V, parts[1])
    extra = isolated(V, z, cut, T)
    Y = R.deflated(M, V, z, B.result)
    TY = action(q, meta, Y, parts[1])
    modes = map(eachindex(z)) do i
        (; rho, ev, gap) = extra[i]
        v = BigFloat.(V[:, i])
        function sandwich(A)
            value = Float64(dot(v, BigFloat.(A.result[:, i])))
            return value, 1.01*(2.01ev*A.f+A.rad+2e-16*abs(value)+1e-18)
        end
        b, eb = sandwich(B)
        c, ec = sandwich(C)
        d, ed = sandwich(E)
        y = BigFloat.(Y[:, i])
        h = R.fm(y)
        @assert h < 1e6
        rhs = BigFloat.(B.result[:, i])-b*v
        lhs = z[i]*y-BigFloat.(TY.result[:, i])
        er = 1.01*(ev*(B.f+abs(b))+eb+B.rad+1e-18)
        el = 1.01*(rho+TY.rad)*h+1e-18
        # The error of the quadratic functional is second order in the
        # residual. The inverse may be indefinite on the other modes.
        defect = 1.01*(R.fm(rhs-lhs)+er+el+1e-18)
        u = Float64(dot(y, 2*rhs-lhs))
        eu = 1.01*(defect^2/gap+h*(2er+el)+2e-16*abs(u)+1e-18)
        row = [(z[i], rho), (b, eb), (c, ec), (d, ed), (u, eu)]
        @assert all(isfinite(a) && isfinite(e) && e >= 0 for (a, e) in row)
        return row
    end
    return (; n, cut, modes, norms)
end

function sector(q, p, X, parts)
    meta = R.metadata(q, p)
    n = size(meta, 2)
    n == 0 && return (; n)
    M = matrix(q, meta, X)
    cut, z, V = roots(M, q)
    println("q=$q parity=$p n=$n retained=", length(z))
    flush(stdout)
    return evaluate(q, meta, M, parts, cut, z, V)
end

const LENGTHS = (80, 160, 256)

function ceilings()
    shorter = Scalar.row("-.017932 -.017930 .0001110")
    return [shorter, Scalar.TIME[160][1:3], Scalar.TIME[256][1:3]]
end

function bounds(sectors)
    @assert sum((2q+1)*v.n for ((q, _), v) in sectors) == D^2
    return map(LENGTHS) do n
        mu, v = Scalar.assess(sectors, n)
        @assert v >= 0
        return (mu.x-mu.r, mu.x+mu.r, v)
    end
end

"""Recompute the long-ring singlet estimates with one spectral decomposition."""
function measure(t)
    @assert !get_zero_subnormals() && rounding(Float64) == RoundNearest
    @assert rounding(BigFloat) == RoundNearest
    return setprecision(BigFloat, 256) do
        X = letters(t)
        clusters = parts(X)
        sectors = Dict{Tuple{Int,Int},Any}()
        for q in 0:12, p in (1, -1)
            sectors[q, p] = sector(q, p, X, clusters)
            GC.gc()
        end
        bounds(sectors)
    end
end

config() = Dict("dimension" => string(D), "shift" => string(Scalar.SHIFT))

function compare(rows, t)
    for (x, y) in zip(rows, measure(t))
        println("Long singlet (shifted energy interval and variance upper) ", Float64.(y))
        @assert x[1] <= y[1] && y[2] <= x[2] && y[3] <= x[3]
    end
end

"""Check the long-ring ceilings and record the trial fingerprint."""
function record(path, t)
    rows = ceilings()
    compare(rows, t)
    meta = study_metadata(config())
    meta["KrylovKit"] = string(pkgversion(R.KrylovKit))
    meta["Nemo"] = string(pkgversion(Bulk.Nemo))
    data = Dict("format" => FORMAT, "metadata" => meta, "payload_sha256" => Bulk.fingerprint(t),
                "bounds" => [string.(x) for x in rows])
    write_result(path, data)
    return rows
end

"""Bind the stored energy enclosures to the bulk trial and optionally recompute them."""
function check(path, t; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == FORMAT && meta["certified"] === false
    @assert meta["config"] == config() && data["payload_sha256"] == Bulk.fingerprint(t)
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    rows = ceilings()
    @assert data["bounds"] == [string.(x) for x in rows]
    full && compare(rows, t)
    return rows
end

end
