# Polynomial gauge. Keep a single square root unevaluated until the last step.
spins(j, k) = abs(j-k):(j+k)
b(j, a) = binomial(big(2j), j+a)
parity(j) = isodd(j) ? -1 : 1
dyadic(q, N) = sign(numerator(q))*isqrt(floor(BigInt, (q*(big(1)<<62))^2/N))
const RAW = Dict{NTuple{3,Int},Tuple{Dict{PairKey,BigInt},F}}()
const CLEB = empty(RAW)
function raw(j, k, s)
    get!(RAW, (j, k, s)) do
        @assert s in spins(j, k)
        A = Dict{PairKey,F}()
        u = F(1)
        for c in (-k):k
            a = c+s
            abs(a)>j && continue
            A[a, c] = u
            c<k && (u*=(j-a)//(k-c))
        end
        for t in s:-1:(1-s), c in (-k):k
            a = c+t-1
            abs(a)>j && continue
            A[a, c] = ((a+j+1)*get(A, (a+1, c), F(0))-(k+c)*get(A, (a, c-1), F(0)))/(s+t)
        end
        den = lcm(denominator.(collect(values(A))))
        z = Dict(key=>BigInt(v*den) for (key, v) in A)
        d = gcd(collect(values(z)))
        P = Dict(key=>div(v, d) for (key, v) in z)
        N = sum(v^2*b(k, c)//b(j, a) for ((a, c), v) in P if a-c==s)
        P, N
    end
end

function cleb(j, k, s)
    get!(CLEB, (j, k, s)) do
        P, N = raw(j, k, s)
        Dict((x, -y)=>parity(j+2k-s+y)*v for ((x, y), v) in P), N
    end
end

function coupling_product(i, k, l, s, t, u)
    A, a = raw(i, k, s)
    B, bb = raw(k, l, t)
    C, c = raw(i, l, u)
    G, g = cleb(s, t, u)
    z = F(0)
    for x in (-i):i
        w = x-u
        abs(w)>l && continue
        v = big(0)
        for y in (-k):k
            m = x-y
            n = y-w
            (abs(m)>s||abs(n)>t) && continue
            v+=A[x, y]*B[y, w]*G[m, n]*b(t, n)
        end
        z+=v*C[x, w]*b(l, w)//b(i, x)
    end
    dyadic(z, a*bb*c*g)
end

function channel_factor(i, k, j, l, s, q)
    X, x = raw(i, k, q)
    Y, y = raw(j, l, q)
    A, a = raw(i, j, s)
    B, bb = raw(k, l, s)
    z = F(0)
    for u in (-i):i
        w = u-q
        abs(w)>k && continue
        tot = big(0)
        for v in (-j):j
            d = v-q
            (abs(d)>l||abs(u-v)>s) && continue
            tot+=Y[v, d]*A[u, v]*B[w, d]*b(s, u-v)*b(l, d)
        end
        z+=tot*X[u, w]//b(i, u)
    end
    z, x*y*a*bb
end

const CHANNEL = Dict{NTuple{6,Int},Int64}()
function channel_coeff(i, k, j, l, s, q)
    get!(CHANNEL, (i, k, j, l, s, q)) do
        u, M = channel_factor(i, k, j, l, s, q)
        v, N = channel_factor(k, i, l, j, s, q)
        @assert u^2*N==v^2*M && parity(i+k+j+l)*u*v>=0
        near(dyadic(u, M), 5)
    end
end

const REC = Dict{NTuple{6,Int},BigInt}()
function recouple(i, j, k, r, L, H)
    get!(REC, (i, j, k, r, L, H)) do
        A, f = cleb(i, j, L)
        B, g = cleb(L, k, r)
        C, h = cleb(i, H, r)
        D, d = cleb(j, k, H)
        z = F(0)
        for u in (-i):i
            abs(r-u)>H && continue
            vtot = big(0)
            for v in (-j):j
                w = r-u-v
                (abs(w)>k||abs(u+v)>L) && continue
                vtot+=A[u, v]*B[u+v, w]*D[v, w]*b(k, w)
            end
            z+=vtot*C[u, r-u]*b(H, r-u)//b(i, u)
        end
        dyadic(z, f*g*h*d)
    end
end

const BOND = Dict{NTuple{4,Int},Int64}()
function bond(i, r, t, s)
    get!(BOND, (i, r, t, s)) do
        near(
            sum(
                recouple(i, 2, 2, s, r, z)*recouple(i, 2, 2, s, t, z)*(2z*(z+1)-5) for
                z in 0:4 if s in spins(i, z)
            ),
            74,
        )
    end
end
