# Spin labels start at zero. Matrix indices always start at one.
indices(m) = 0:(length(m)-1)
function regions(m, q)
    g = Dict{PairKey,UnitRange{Int}}()
    n = 0
    for i in indices(m), k in indices(m)
        q in spins(i, k) || continue
        d = m[i+1]*m[k+1]
        g[i, k] = (n+1):(n+d)
        n+=d
    end
    g, n
end

# The singlet files stream entire rows across blocks. Charged trials
# use a different block-major convention, implemented in angular.jl.
function trial(m, x)
    region, n = regions(m, 2)
    @assert n==length(x) && all(z->z isa Integer && abs(big(z))<1<<52, x)
    X = Dict((i, k)=>zeros(Int64, m[i+1], m[k+1]) for (i, k) in keys(region))
    p = 0
    for i in indices(m), a in 1:m[i+1], k in indices(m)
        haskey(X, (i, k)) || continue
        for b in 1:m[k+1]
            p+=1
            X[i, k][a, b] = x[p]
        end
    end
    X
end

function initial(m, X)
    pp, n = regions(m, 2)
    A = zeros(Int64, 1, n)
    for (key, r) in pp
        A[1, r] = vec(permutedims(X[key]))
    end
    @assert maximum(abs, A)<=16<<47
    Ball(A, -47)
end

function prolong(m, X, s, u)
    pp, nc = regions(m, s)
    qq, nr = regions(m, u)
    rows = Rows([Tuple{Int,Int64}[] for _ in 1:nr])
    for ((i, k), a) in pp, l in indices(m)
        haskey(qq, (i, l)) && haskey(X, (k, l)) || continue
        b = qq[i, l]
        g = coupling_product(i, k, l, s, 2, u)
        for x in 0:(m[i+1]-1), y in 1:m[k+1], z in 1:m[l+1]
            v = near(X[k, l][y, z]*g, 56)
            push!(rows[b[x*m[l+1]+z]], (a[x*m[k+1]+y], v))
        end
    end
    sparseball(rows, nc, -53)
end

function hamiltonian(paths, n)
    ix = Dict(p=>i for (i, p) in enumerate(paths))
    out = SparseBall[]
    for a in 1:(n-1)
        rows = [Tuple{Int,Int64}[] for _ in paths]
        for (i, p) in enumerate(paths)
            if a==1
                z = p[2]
                push!(rows[i], (i, (2z*(z+1)-5)<<50))
            else
                j, r, d = p[a-1], p[a], p[a+1]
                for t in spins(j, 2)
                    d in spins(t, 2) || continue
                    w = copy(p)
                    w[a] = t
                    push!(rows[i], (ix[w], bond(j, r, t, d)))
                end
            end
        end
        push!(out, sparseball(rows, length(rows), -52; bond = true, diagonal = a==1))
    end
    out
end

# Retain a word only if it can still touch every bond in this cluster.
function connected(paths, n, K, B)
    H = hamiltonian(paths, n)
    full = (1<<(n-1))-1
    state = Dict(0=>center(B))
    out = Dict{Int,Ball}()
    for j in 1:K
        layer = Dict{Int,Ball}()
        for mask in 1:full
            n-1-(K-j)<=count_ones(mask)<=j || continue
            terms = Ball[]
            for (a, h) in enumerate(H)
                bit = 1<<(a-1)
                mask&bit==0 && continue
                for src in (mask, mask⊻bit)
                    haskey(state, src) && push!(terms, h*state[src])
                end
            end
            layer[mask] = add(terms)
        end
        state = layer
        haskey(state, full) || continue
        V = state[full]
        Z = transpose(center(B))*V
        # Reversal of each word gives the same sum, so both cross terms agree.
        r = cm(B.nm, V.rad)+2*cm(B.rad, V.nm+V.rad)+cm(B.rad, B.rad)*(9*(n-1))^j
        out[j] = radius(Z, Z.rad+r)
    end
    out
end

function clusters(m, X, K)
    A = initial(m, X)
    B = Dict(2=>A)
    U = Dict((0, 0)=>Dict(2=>transpose(A)*A))
    Y = Dict{PairKey,SparseBall}()
    paths = Dict(2=>[[2]])
    for n in 2:(K+1)
        pieces = Dict{Int,Vector{Ball}}()
        newpaths = Dict{Int,Vector{Vector{Int}}}()
        for (s, pp) in paths, r in spins(s, 2)
            append!(get!(newpaths, r, Vector{Int}[]), [vcat(p, r) for p in pp])
            d = last(regions(m, r))
            d==0 && continue
            val = if haskey(B, s)
                h = get!(() -> prolong(m, X, s, r), Y, (s, r))
                transpose(h*transpose(B[s]))
            else
                Ball(zeros(Int64, length(pp), d), 0)
            end
            push!(get!(pieces, r, Ball[]), val)
        end
        paths = newpaths
        B = Dict(s=>joinrows(v) for (s, v) in pieces)
        for (s, M) in B
            @assert size(M.x, 1)==length(paths[s])
            for (j, Z) in connected(paths[s], n, K, M)
                get!(U, (n-1, j), Dict{Int,Ball}())[s] = Z
            end
        end
        println("Cluster length ", n)
    end
    U
end


# Reshape each disjoint (i,j;k,l) block to (i,k;j,l), accumulating at
# most eleven signed products per entry before the single rounding.
function channel(m, q, U, degree)
    rr, N = regions(m, q)
    e = maximum(V.e for V in values(U) if V.nm!=0)
    total = zeros(Int128, N, N)
    radius = big(0)
    active = false
    @assert length(U)<=11
    for (s, V) in U
        pp, M = regions(m, s)
        @assert size(V.x)==(M, M)
        mx = 0
        for ((i, k), a) in rr, ((j, l), b) in rr
            haskey(pp, (i, j)) && haskey(pp, (k, l)) || continue
            c = channel_coeff(i, k, j, l, s, q)
            @assert -(1<<59)<=c<=1<<59
            mx = max(mx, abs(c))
            (iszero(c)||iszero(V.nm)) && continue
            h = e-V.e
            @assert 0<=h<=63
            A, B, C, D = m[i+1], m[j+1], m[k+1], m[l+1]
            u, v = pp[i, j], pp[k, l]
            for x in 0:(A-1), y in 1:B, z in 0:(C-1), w in 1:D
                t = widemul(V.x[u[x*B+y], v[z*D+w]], c)
                total[a[x*C+z+1], b[(y-1)*D+w]]+=h==0 ? t : sign(t)*near(abs(t), h)
            end
        end
        radius+=cld((mx+1)*V.rad+V.nm, 1<<57)
        if mx>0 && V.nm>0
            active = true
            e!=V.e && (radius+=upscale(N, R+e-58))
        end
    end
    active || return Ball(zeros(Int64, N, N), 0, radius)
    z = pack(total, e-57, radius)
    degree<=1 && return z
    f = factorial(degree)
    Ball(fld.(z.x .+ (f÷2), f), z.e, cld(z.rad, f)+upscale(N, R+z.e-1))
end
