# Paper V, Sec. IV. The two-insertion quintet and one-insertion odd twisted trials use
# the same block convolution. See quintets/README.md and small_twists/README.md in
# Spin2Proof for the binary64 error estimates. As in CertifiedGaps.VerifiedSpectra, the
# only BLAS assumption is a standard dot product (any order, including FMA). Four real
# products implement a complex product, avoiding assumptions about complex BLAS.

struct Block{T}
    x::Matrix{T}
    r::Float64
    f::Float64
    function Block(x::Matrix{T}, r) where {T}
        radius = (r + 1e-105) * 1.0000001
        @assert r >= 0 && radius < 1e50
        new{T}(x, radius, frobenius(x))
    end
end

function frobenius(x)
    @assert length(x) <= 25_000_000
    s = sum(t -> real(t)^2, x)
    if eltype(x) <: Complex
        s += sum(t -> imag(t)^2, x)
    end
    @assert 0 <= s < 1e80
    return (sqrt(s) + 1e-130) * 1.0000001
end

function Base.:+(a::Block, b::Block)
    Block(a.x + b.x, a.r + b.r + 4e-16 * (a.f + b.f))
end

real_products(x::Matrix{Float64}, y::Matrix{Float64}) = x * y
function real_products(x::Matrix{ComplexF64}, y::Matrix{ComplexF64})
    a, b, c, d = real(x), imag(x), real(y), imag(y)
    return complex.(a * c - b * d, a * d + b * c)
end

function Base.:*(a::Block, b::Block)
    m, s = size(a.x)
    k, n = size(b.x)
    @assert s == k && 1 <= min(m, n, s) && max(m, n, s) <= 5000
    err = a.f * b.r + a.r * (b.f + b.r) + 6e-16 * (s + 2) * a.f * b.f
    return Block(real_products(a.x, b.x), err)
end

function phased(a::Block{T}, z) where {T}
    isone(z) && return a
    err = T === Float64 ? 3e-15 : 4e-15
    return Block(a.x * z, max(1.0, abs(z)) * (a.r + err * a.f))
end

# Multiples of π are exact. Evaluate other phases with rational arithmetic before
# conversion to binary64. A sign from an odd, staggered insertion costs no phase error.
function unit_phase(k, n)
    k % n == 0 && return isodd(k ÷ n) ? -1 : 1
    grid = big(10)^38
    x = (round(BigInt, machin(32) * grid) * mod(k, 2n))//(grid * n)
    a = [Exact(1), Exact(0)]
    term = Exact(1)
    for j in 1:71
        term = term * x / j
        a[1+j%2] += (-1)^(j ÷ 2) * term
    end
    return ComplexF64(a...)
end

struct Trial{T}
    n::Int
    k::Int
    base::Int
    sectors::Dict{Int,Vector{CartesianIndex{2}}}
    matrices::Matrix{Matrix{T}}
end

function dyadic(x, charge, target)
    D = size(charge, 1)
    @assert length(x) == D && all(row -> length(row) == D, x)
    y = zeros(D, D)
    for i in 1:D, j in 1:D
        t = x[i][j]
        @assert t isa Int && -2^53 < t < 2^53
        @assert iszero(t) || charge[i, j] == target
        y[i, j] = t * 2.0^-44
    end
    return y
end

function read_trial(file, n, k)
    data = JSON3.read(read(file, String))
    @assert data.n === n && iseven(n) && 4 <= n <= 1024
    @assert 0 < length(data.m) < 1000 && all(q -> q isa Int && -100 < q < 100, data.m)
    @assert length(data.P) == 5 && !haskey(data, :X)
    m = collect(data.m)
    charge = m .- transpose(m)
    sectors = Dict(q => findall(==(q), charge) for q in unique(charge))
    if k == 0
        @assert length(data.B) == length(data.C) == 5
        matrices = [
            dyadic(col[i], charge, i - 3 + j) for
            i in 1:5, (j, col) in zip(0:2, (data.P, data.B, data.C))
        ]
        return Trial(n, k, 3, sectors, matrices)
    end
    @assert data.k === k && k in (1, n + 1)
    @assert length(data.Re) == length(data.Im) == 5
    matrices = Matrix{Matrix{ComplexF64}}(undef, 5, 2)
    for i in 1:5
        matrices[i, 1] = complex.(dyadic(data.P[i], charge, i - 3))
        matrices[i, 2] =
            complex.(dyadic(data.Re[i], charge, i - 2), dyadic(data.Im[i], charge, i - 2))
    end
    return Trial(n, k, 2, sectors, matrices)
end

delta(g, b) = b % g.base - b ÷ g.base
masks(g) = 0:(g.base^2-1)
abs1(x) = abs(real(x)) + abs(imag(x))

# d=2 represents the identity. Otherwise d=0 means Sz and d=±1 a ladder divided by √2.
function single(g::Trial{T}, d) where {T}
    out = Dict{Tuple{Int,Int},Block{T}}()
    for (q, cols) in g.sectors, b in masks(g)
        h = q + delta(g, b) + (d == 2 ? 0 : d)
        haskey(g.sectors, h) || continue
        rows = g.sectors[h]
        val = zeros(T, length(rows), length(cols))
        rad = zeros(size(val))
        for j in 1:5
            i = d == 2 ? j : j + d
            1 <= i <= 5 || continue
            z = d == 2 ? 1.0 : d == 0 ? Float64(j - 3) : sqrt((6 - (j - 3) * (i - 3)) * 0.5)
            U, V = g.matrices[i, 1+b%g.base], g.matrices[j, 1+b÷g.base]
            for (s, c) in enumerate(cols), (r, a) in enumerate(rows)
                x, y = U[a[1], c[1]], V[a[2], c[2]]
                t = x * conj(y) * z
                val[r, s] += t
                rad[r, s] += T === Float64 ? 3e-15 * abs(t) : 2e-14 * abs(z) * abs1(x) * abs1(y)
            end
        end
        out[q, b] = Block(val, 1.000001 * frobenius(rad))
    end
    return out
end

function phase_table(g::Trial{T}, L) where {T}
    g.k == 0 && return [(-1)^(L * abs(delta(g, b))) for b in masks(g)]
    return T[unit_phase(L * delta(g, b) * g.k, g.n) for b in masks(g)]
end

# The two base digits of b count insertions on the ket and bra. Splitting b
# without a carry enumerates all admissible degree pairs in the product. The
# right block changes the intermediate charge by its degree difference minus d.
function combine(g, x, y, L, d = 0)
    out = empty(x)
    phases = phase_table(g, L)
    for q in keys(g.sectors), b in masks(g)
        haskey(g.sectors, q + delta(g, b)) || continue
        for i in 0:b
            i % g.base <= b % g.base || continue
            j = b - i
            u = q + delta(g, j) - d
            haskey(x, (u, i)) && haskey(y, (q, j)) || continue
            z = phased(x[u, i] * y[q, j], phases[j+1])
            out[q, b] = haskey(out, (q, b)) ? out[q, b] + z : z
        end
    end
    return out
end

function segment(g, T, n)
    n == 1 && return T
    half = segment(g, T, n ÷ 2)
    both = combine(g, half, half, n ÷ 2)
    return iseven(n) ? both : combine(g, both, T, n - 1)
end

# Real part of the trace with the seam sign, with the input radii and dot-product error.
function scalar(g, x, y, L)
    phases = phase_table(g, L)
    s = e = a0 = 0.0
    count = 0
    for ((q, j), B) in y
        key = (q + delta(g, j), g.base^2 - 1 - j)
        haskey(x, key) || continue
        A = phased(x[key], phases[j+1])
        @assert size(transpose(A.x)) == size(B.x)
        count += 1
        sign = g.k != 0 && isodd(q) ? -1 : 1
        s += sign * sum(real, transpose(A.x) .* B.x)
        a0 += A.f * B.f
        e += A.f * B.r + A.r * (B.f + B.r) + 3e-16 * (length(B.x) + 12) * A.f * B.f
    end
    return s, (e + 4e-16 * (count + 1) * a0 + 1e-100) * 1.000001
end

function trial_interval(g)
    T = single(g, 2)
    V = segment(g, T, g.n - 2)
    Q = combine(g, T, T, 1)
    N, dN = scalar(g, Q, V, 2)
    H = Dict(k => phased(v, 4.75) for (k, v) in Q)
    for j in (0, 1, -1)
        U = single(g, j)
        W = j == 0 ? U : single(g, -j)
        merge!(+, H, combine(g, U, W, 1, j))
    end
    E, dE = scalar(g, H, V, 2)
    @assert N > dN >= 0 && dE >= 0 && all(isfinite, (N, dN, E, dE))
    lo, hi = Exact(E) - Exact(dE), Exact(E) + Exact(dE)
    lower = g.n * (lo / (Exact(N) + sign(lo) * Exact(dN)) - 19//4)
    upper = g.n * (hi / (Exact(N) - sign(hi) * Exact(dN)) - 19//4)
    return lower, upper
end

"""Check the five quintets or the ten short-ring twisted Rayleigh quotients."""
function check_charged(dir, twisted)
    for (n, q, a, b) in CHARGED_CAPS
        D = n == 16 ? 24 : 49
        for (k, cap) in (twisted ? ((n + 1, a), (1, b)) : ((0, q),))
            filename = twisted ? "z$(D)_$(n)_$(k÷n).json" : "p29_$n.json"
            g = read_trial(joinpath(dir, filename), n, k)
            l, u = trial_interval(g)
            units = ceil(BigInt, (u + n * 4761248//10^6) * 10^7)
            @assert l <= u && units <= cap (filename, units, cap)
            println(filename, " shifted upper in units of 10^-7: ", units, " ≤ ", cap)
            flush(stdout)
        end
    end
end
