# Integer centers with Frobenius radii in units 2^-148. No native libraries.
const R = 148
const ONE = big(1)<<R
const F = Rational{BigInt}
const PairKey = Tuple{Int,Int}
pow2(k) = F(2)^k
uproot(x) = iszero(x) ? big(0) : isqrt(big(x)-1)+1
upscale(x, e) = cld(big(x), big(1)<<max(-e, 0)) << max(e, 0)
quant(k, e, n) = k>0 ? upscale(uproot(n), e+R-1) : big(0)
cm(x, y) = cld(x*y, ONE)
near(x, k) = (x+(one(x)<<(k-1)))>>k

struct Ball
    x::Matrix{Int64}
    e::Int
    rad::BigInt
    nm::BigInt
end

function Ball(x::Matrix{Int64}, e, r = 0)
    @assert r>=0 && 0<length(x)<2^23 && all(t->-(1<<53)<=t<=1<<53, x)
    # Chunk the sum of squares so every Int128 accumulation fits.
    s = big(0)
    for k in 1:(2^19):length(x)
        s+=sum(i->widemul(x[i], x[i]), k:min(k+2^19-1, length(x)))
    end
    Ball(x, e, r, upscale(uproot(s), e+R))
end

radius(a, r) = Ball(a.x, a.e, r, a.nm)
center(a) = radius(a, 0)
Base.transpose(a::Ball) = Ball(permutedims(a.x), a.e, a.rad, a.nm)
cross(a, b) = cm(a.nm+a.rad, b.rad)+cm(b.nm, a.rad)
function pairing(a, b)
    @assert size(a.x)==reverse(size(b.x))
    t = permutedims(b.x)
    s = big(0)
    for k in 1:(2^19):length(t)
        s+=sum(i->widemul(a.x[i], t[i]), k:min(k+2^19-1, length(t)))
    end
    (s*pow2(a.e+b.e), cross(a, b))
end


function pack(t::Matrix{Int128}, e, r)
    h = maximum(abs, t)
    k = iszero(h) ? 0 : 128-leading_zeros(h)-53
    # Match the archive's ties-away-from-zero reduction.
    x = map(z->Int64(k<=0 ? z<<(-k) : sign(z)*near(abs(z), k)), t)
    Ball(x, e+k, r+quant(k, e+k, length(t)))
end

function Base.:*(a::Ball, b::Ball)
    # Up to 2^12 products of two 53-bit entries fit signed Int128.
    m, k = size(a.x)
    n = size(b.x, 2)
    @assert k==size(b.x, 1) && k<=4096
    at = permutedims(a.x)
    t = Matrix{Int128}(undef, m, n)
    @inbounds for j in 1:n, i in 1:m
        z = Int128(0)
        @simd for h in 1:k
            z+=widemul(at[h, i], b.x[h, j])
        end
        t[i, j] = z
    end
    pack(t, a.e+b.e, cross(a, b))
end

function add(v)
    # At most 64 terms of magnitude 2^(53+63) fit signed Int128.
    length(v)==1 && return only(v)
    @assert 1<=length(v)<=64
    r = sum(z->z.rad, v)
    u = filter(z->z.nm!=0, v)
    isempty(u) && return Ball(zero(first(v).x), 0, r)
    e = minimum(z->z.e, u)
    t = zeros(Int128, size(first(u).x))
    for z in u
        @assert z.e-e<=63 && size(z.x)==size(t)
        t .+= Int128.(z.x) .<< (z.e-e)
    end
    pack(t, e, r)
end

function joinrows(v)
    length(v)==1 && return only(v)
    e = maximum(z.e for z in v if z.nm>0)
    x = reduce(vcat, [z.x .>> max(e-z.e, 0) for z in v])
    r = uproot(sum((z.rad+(e>z.e ? upscale(uproot(length(z.x)), R+e) : 0))^2 for z in v))
    Ball(x, e, r)
end


const Rows = Vector{Vector{Tuple{Int,Int64}}}
struct SparseBall
    rows::Rows
    e::Int
    rad::BigInt
    op::BigInt
end

function sparseball(rows, nc, e; bond = false, diagonal = false)
    cols = zeros(BigInt, nc)
    mx = big(0)
    for row in rows
        @assert length(row)<=64
        mx = max(mx, sum((abs(big(v)) for (_, v) in row); init = big(0)))
        for (i, v) in row
            @assert abs(big(v))<=1<<56
            cols[i]+=abs(v)
        end
    end
    r = uproot(sum(length, rows))*(ONE>>(-e))
    op = upscale(uproot(mx*maximum(cols)), R+e)
    if bond
        op = min(op, 9*ONE+r)
        r = diagonal ? big(0) : 5*(ONE>>52)
    end
    SparseBall(rows, e, r, op)
end

function Base.:*(a::SparseBall, b::Ball)
    t = zeros(Int128, length(a.rows), size(b.x, 2))
    for j in axes(t, 2), i in axes(t, 1)
        z = Int128(0)
        for (k, v) in a.rows[i]
            z+=widemul(v, b.x[k, j])
        end
        t[i, j] = z
    end
    pack(t, a.e+b.e, cm(a.rad, b.nm+b.rad)+cm(a.op, b.rad))
end
