# Spin multiplets for the D = 686 periodic trial. The primitive integer
# tensors are normalized by a single rational squared norm per multiplet.
const tensorcache = Dict{NTuple{3,Int},Tuple{Dict{Tuple{Int,Int},BigInt},Q}}()
const dyad = big(1)<<62
choose(j, a) = binomial(big(2j), j+a)
function raw(j, k, s)
    get!(tensorcache, (j, k, s)) do
        @assert s in spins(j, k)
        A = Dict{Tuple{Int,Int},Q}()
        u = one(Q)
        for c in (-k):k
            a = c+s
            abs(a)<=j || continue
            A[a, c] = u
            c<k && (u*=(j-a)//(k-c))
        end
        for t in s:-1:(1-s), c in (-k):k
            a = c+t-1
            abs(a)<=j || continue
            z = (a+j+1)*get(A, (a+1, c), zero(Q))-(k+c)*get(A, (a, c-1), zero(Q))
            A[a, c] = z/(s+t)
        end
        den = reduce(lcm, denominator.(values(A)))
        coeff = Dict(key=>BigInt(x*den) for (key, x) in A)
        d = reduce(gcd, values(coeff))
        P0 = Dict(key=>v÷d for (key, v) in coeff)
        norm = sum(v^2*choose(k, c)//choose(j, a) for ((a, c), v) in P0 if a-c==s)
        P0, norm
    end
end

const clebcache = empty(tensorcache)
function cleb(i, k, s)
    get!(clebcache, (i, k, s)) do
        A, N = raw(i, k, s)
        Dict((x, -y)=>parity(i+2k-s+y)*v for ((x, y), v) in A), N
    end
end
function dyadicfactor(z, N)
    q = (z*dyad)^2/N
    w = sign(numerator(z))*isqrt(numerator(q)÷denominator(q))
    @assert abs(w)<big(1)<<64
    BigFloat(w)/dyad
end

const productcache = Dict{NTuple{6,Int},BigFloat}()
function tensorproduct(i, k, l, s, t, u)
    get!(productcache, (i, k, l, s, t, u)) do
        A, a = raw(i, k, s)
        B, b = raw(k, l, t)
        C, c = raw(i, l, u)
        G, g = cleb(s, t, u)
        z = zero(Q)
        for x in (-i):i
            w = x-u
            abs(w)<=l || continue
            ysum = big(0)
            for y in (-k):k
                m = x-y
                n = y-w
                abs(m)<=s && abs(n)<=t || continue
                ysum += A[x, y]*B[y, w]*G[m, n]*choose(t, n)
            end
            z += ysum*C[x, w]*choose(l, w)//choose(i, x)
        end
        dyadicfactor(z, a*b*c*g)
    end
end

const channelcache = empty(productcache)
function channel(i, k, j, l, s, q)
    get!(channelcache, (i, k, j, l, s, q)) do
        X, x = raw(i, k, q)
        Y, y = raw(j, l, q)
        A, a = raw(i, j, s)
        B, b = raw(k, l, s)
        z = zero(Q)
        for u in (-i):i
            w = u-q
            abs(w)<=k || continue
            vsum = big(0)
            for v in (-j):j
                d = v-q
                abs(d)<=l && abs(u-v)<=s || continue
                vsum += Y[v, d]*A[u, v]*B[w, d]*choose(s, u-v)*choose(l, d)
            end
            z += vsum*X[u, w]//choose(i, u)
        end
        dyadicfactor(z, x*y*a*b)
    end
end

function recouple(a, b, c, r, L, R)
    A, f = cleb(a, b, L)
    B, g = cleb(L, c, r)
    C, h = cleb(a, R, r)
    D, k = cleb(b, c, R)
    z = zero(Q)
    for u in (-a):a
        abs(r-u)<=R || continue
        vtot = big(0)
        for v in (-b):b
            w = r-u-v
            abs(w)<=c && abs(u+v)<=L || continue
            vtot += A[u, v]*B[u+v, w]*D[v, w]*choose(c, w)
        end
        z += vtot*C[u, r-u]*choose(R, r-u)//choose(a, u)
    end
    dyadicfactor(z, f*g*h*k)
end

# Native inputs are row-major arrays. Their 16-byte slots contain either a
# padded x87 long double or a GCC binary128. Convert once, rounding to nearest.
function pack(x)
    iszero(x) && return zero(UInt128)
    p = quad ? 113 : 64
    a = BigFloat(abs(x); precision = p)
    e = exponent(a)+16383
    @assert 0<e<32767
    m = UInt128(ldexp(significand(a), p-1))
    u = UInt128(e+(Int(x<0)<<15))
    quad ? (u<<112)|(m-(UInt128(1)<<112)) : (u<<64)|m
end
function unpack(x::UInt128)
    p = quad ? 112 : 64
    u = Int((x>>p)&0xffff)
    e = u&0x7fff
    @assert e<32767
    m = x&((UInt128(1)<<p)-1)
    if quad && e>0
        m += UInt128(1)<<112
    end
    ldexp(BigFloat(m), max(e, 1)-16383-(quad ? 112 : 63))*(u>=32768 ? -1 : 1)
end

function fm(x)
    @assert length(x)<=10^8
    y = Float64(sqrt(sum(abs2, x)))
    @assert 0<=y<1e40
    (y+1e-100)*1.000001
end

struct Block
    x::Matrix{BigFloat}
    r::Float64
    f::Float64
    native::Matrix{UInt128}
    function Block(a, e = 0.0)
        x = BigFloat.(a)
        f = fm(x)
        # Allow one additional conversion before the native contraction.
        r = (e+1e-19*f+1e-100)*1.000001
        @assert e>=0 && r<1e-10
        new(x, r, f, pack.(transpose(x)))
    end
end
Base.:+(a::Block, b::Block) = Block(a.x+b.x, a.r+b.r+1e-19*(a.f+b.f))
function Base.:*(a::Block, b::Block)
    @assert size(a.x, 2)<=40
    Block(a.x*b.x, a.r*b.f+(a.f+a.r)*b.r+6e-18*a.f*b.f)
end
function weighted(a, w, err = 3e-19)
    z = abs(Float64(w))
    Block(a.x*w, z*a.r+(a.f+a.r)*err+1e-19*a.f*z)
end
const mult = [10, 31, 34, 25, 15, 7, 2]
const start = cumsum([0; mult])
const spins686 = 0:6
indices(j) = (start[j+1]+1):start[j+2]
weight(s) = s*(s+1)÷2-6+BigFloat(4761248)/1000000

function couple(A, B, s, t, u)
    out = Dict{Tuple{Int,Int},Block}()
    for i in spins686, l in spins686
        u in spins(i, l) || continue
        for k in spins686
            haskey(A, (i, k)) && haskey(B, (k, l)) || continue
            term = weighted(A[i, k]*B[k, l], tensorproduct(i, k, l, s, t, u))
            out[i, l] = haskey(out, (i, l)) ? out[i, l]+term : term
        end
    end
    out
end

function triples(X)
    A = Dict(
        (i, k)=>Block(X[indices(i), indices(k)]) for i in spins686 for
        k in spins686 if 2 in spins(i, k)
    )
    pairs = map(0:4) do s
        B = couple(A, A, 2, 2, s)
        (s, Dict(k=>weighted(v, weight(s), 2e-18) for (k, v) in B), B)
    end
    triple = empty(pairs)
    for r in 0:6
        good = [j for j in 0:4 if r in spins(j, 2)]
        F = Dict(j=>couple(A, pairs[j+1][3], 2, j, r) for j in good)
        for s in good
            T = couple(pairs[s+1][2], A, s, 2, r)
            U = empty(T)
            for j in good
                w = weight(j)*recouple(2, 2, 2, r, s, j)
                for (key, v) in F[j]
                    term = weighted(v, w, 8e-18)
                    U[key] = haskey(U, key) ? U[key]+term : term
                end
            end
            push!(triple, (r, T, U))
        end
    end
    pairs, triple
end
