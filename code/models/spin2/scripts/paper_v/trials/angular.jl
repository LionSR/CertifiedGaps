# Magnetic factors for rank-one insertions. Check every allowed magnetic
# component, including the zeros, before reducing the multiplicity spaces.
adj(q, p) = 1 in spins(q, p)
shifts(t) = t==:G ? (-1:1) : (t==:U ? (1:1) : (-1:-1))
const FACTORS = Dict{Tuple{Int,Int,Symbol},Dict{PairKey,F}}()
function factor(q, p, t, m, a)
    adj(q, p) || return F(0)
    tab = get!(FACTORS, (q, p, t)) do
        P, _ = raw(1, p, q)
        z = Dict{PairKey,BigInt}()
        for i in (-q):q, j in shifts(t)
            abs(i-j)<=p || continue
            u = parity(i)*b(q, i)*P[j, j-i]
            z[i, j] = t==:G && j!=0 ? 2*j*u : u
        end
        d = maximum(abs, values(z))
        Dict(key=>u//d for (key, u) in z)
    end
    get(tab, (m, a), F(0))
end

function coupling(q, p, t, i, j, k)
    A, N = raw(i, k, q)
    if t==:U
        B, K = raw(j, k, p)
        D, W = raw(i, j, 1)
    elseif t==:V
        B, K = raw(i, j, p)
        D, W = raw(k, j, 1)
    else
        B, K = raw(i, k, p)
        W = 1
    end
    val = nothing
    for m in (-q):q, a in shifts(t)
        abs(m-a)<=p || continue
        z = F(0)
        for x in (-i):i
            y = x-m
            abs(y)<=k || continue
            h = A[x, y]*b(q, m)//b(i, x)
            if t==:U && abs(x-1)<=j
                z+=h*b(k, y)*D[x, x-1]*B[x-1, y]
            elseif t==:V && abs(y-1)<=j
                z+=h*b(j, y-1)*D[y, y-1]*B[x, y-1]
            elseif t==:G && abs(x-a)<=i
                z+=h*b(k, y)*B[x-a, y]*(a==0 ? x : i+1-a*x)
            end
        end
        c = factor(q, p, t, m, a)
        if c!=0 && val===nothing
            val = z/c
        else
            @assert c==0 ? z==0 : z==c*val
        end
    end
    dyadic(val, N*K*W)
end

function basic(m, X, q, p, t)
    a, N = regions(m, q)
    d, M = regions(m, p)
    B = zeros(Int64, N, M)
    if t==:G
        for ((i, k), s) in a
            haskey(d, (i, k)) || continue
            v = near(coupling(q, p, t, i, 0, k), 14)
            for (r, c) in zip(s, d[i, k])
                B[r, c] = v
            end
        end
        return Ball(B, -48, upscale(uproot(N), R-48))
    end
    for ((i, k), s) in a, j in indices(m)
        ij = t==:U ? (j, k) : (i, j)
        link = t==:U ? (i, j) : (k, j)
        haskey(d, ij)&&haskey(X, link) || continue
        c = coupling(q, p, t, i, j, k)
        v = map(z->Int64(near(c*z, 62)), X[link])
        B[s, d[ij]] =
            t==:U ? kron(v, Matrix{Int64}(I, m[k+1], m[k+1])) :
            kron(Matrix{Int64}(I, m[i+1], m[i+1]), v)
    end
    Ball(B, -47, upscale(uproot(N*M), R-47))
end

function unpack(m, x, t)
    r, N = regions(m, t)
    @assert length(x)==N && all(v->v isa Integer && abs(big(v))<1<<50, x)
    Dict((i, k)=>permutedims(reshape(x[s], m[k+1], m[i+1])) for ((i, k), s) in r)
end

function links(row)
    m = collect(row.multiplicities)
    @assert m in ([3, 5, 6, 5, 3, 1], [4, 6, 7, 6, 3, 1])
    K = clusters(m, unpack(m, row.site, 2), 1)
    X = unpack(m, row.link, 1)
    qs = 0:(2*(length(m)-1))
    E = Dict(q=>channel(m, q, K[0, 0], 0) for q in qs)
    H = Dict(q=>channel(m, q, K[1, 1], 1) for q in qs)
    U = Dict{PairKey,Ball}()
    V = empty(U)
    O = empty(U)
    neighbors = Dict(q=>[p for p in qs if adj(q, p)] for q in qs)
    for q in qs, p in neighbors[q]
        U[q, p] = basic(m, X, q, p, :U)
        V[q, p] = basic(m, X, q, p, :V)
        G = basic(m, X, q, p, :G)
        B = E[q]*G
        O[q, p] = add([G*E[p], Ball(-B.x, B.e, B.rad, B.nm)])
    end
    UV = Dict((r, s, t)=>U[r, s]*V[s, t] for r in qs for s in neighbors[r] for t in neighbors[s])
    OU = Dict((q, r, s)=>O[q, r]*U[r, s] for q in qs for r in neighbors[q] for s in neighbors[r])
    (; E, H, U, V, O, neighbors, UV, OU)
end
