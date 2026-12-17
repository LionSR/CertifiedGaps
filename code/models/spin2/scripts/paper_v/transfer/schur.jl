# Spatial Krylov trial, using the checked Schur complement for large blocks.
function dyadic(A)
    @assert eltype(A)==Int && issymmetric(A) && maximum(diff(A.colptr))<=256
    @assert maximum(abs, A.nzval)<1<<53 && maximum(sum(abs, A; dims = 1))<256<<46
    A*2.0^-46
end

function initialhalf(seed)
    (; sp, t, q, dim)=inputs(seed, 210)
    ids = sort(unique(sp))
    occ = Dict(j=>findall(==(j), sp) for j in ids)
    ms = Dict(j=>length(occ[j]) for j in ids)
    Q0 = Dict(j=>diagm(q[occ[j]] .* 16) for j in ids)
    raw = Dict(
        (j, h)=>[t[a][b] for a in occ[j], b in occ[h]] for j in ids for
        h in ids if 1 in spins(j, h)
    )
    (; D = dim, edges = 0, ms, q = Q0, t = raw)
end

function growhalf(lib, old)
    D = old.D*5
    ms = Dict{Int,Int}()
    idx = Dict{Int,Dict{Int,UnitRange{Int}}}()
    for u in 0:(maximum(keys(old.ms))+2)
        n = 0
        cuts = Dict{Int,UnitRange{Int}}()
        for j in sort(collect(keys(old.ms)))
            u in spins(j, 2) || continue
            cuts[j] = (n+1):(n+old.ms[j])
            n += old.ms[j]
        end
        if n>0
            idx[u] = cuts
            ms[u] = n
        end
    end
    @assert sum((2j+1)*v for (j, v) in ms)==D
    q = Dict{Int,Matrix{Int}}()
    t = Dict{Tuple{Int,Int},Vector{Tuple{UnitRange{Int},UnitRange{Int},Q}}}()
    spectral = Dict()
    for (u, n) in ms
        a = zeros(Int, n, n)
        for (j, g) in idx[u]
            a[g, g] = old.q[j]
            for (h, r) in idx[u]
                haskey(old.t, (j, h)) || continue
                f = -30*dotcoef(j, 2, u, h, 2)
                if old.edges==0
                    z = rounded.(scaled(f) .* old.t[j, h], 96)
                    @assert maximum(abs, z)<1<<55
                    a[g, r] .+= z
                else
                    for (i, c, d) in old.t[j, h]
                        w = rounded(scaled(f*d), 54)
                        @assert abs(w)<1<<55
                        for (ii, cc) in zip(g[i], r[c])
                            a[ii, cc] += w
                        end
                    end
                end
            end
        end
        @assert maximum(count(!iszero, a; dims = 2))<80 && maximum(abs, a)<1<<54
        q[u] = a
        for v in keys(ms)
            1 in spins(u, v) || continue
            for (j, g) in idx[u]
                haskey(idx[v], j) || continue
                f = 30*parity(u+v)*red(2, j, u, 2, v, 1)
                iszero(f) && continue
                entries = get!(t, (u, v), Tuple{UnitRange{Int},UnitRange{Int},Q}[])
                push!(entries, (g, idx[v][j], f))
            end
        end
        spectral[u] = solve(lib, dyadic(sparse(a)), true)
    end
    (; D, edges = old.edges+1, ms, q, t, spectral)
end

function joint(L, R, J)
    n = 0
    spaces = Dict{Tuple{Int,Int},Int}()
    for (j, a) in L.ms, (k, b) in R.ms
        J in spins(j, k) || continue
        spaces[j, k] = n
        n += a*b
    end
    (; L, R, J, n, deg = 2J+1, spaces)
end

function jointmatrix(W)
    (; L, R, J, n, spaces)=W
    # In each product basis the right index runs fastest.
    rows = Int32[]
    cols = Int32[]
    data = Int[]
    for ((j, k), s) in spaces
        a, b = L.ms[j], R.ms[k]
        B = kron(sparse(L.q[j]), sparse(I, b, b))+kron(sparse(I, a, a), sparse(R.q[k]))
        i, l, x = findnz(B)
        append!(rows, i .+ s)
        append!(cols, l .+ s)
        append!(data, x)
        counts = zeros(Int, a*b)
        for ((u, v), start) in spaces
            haskey(L.t, (j, u)) && haskey(R.t, (k, v)) || continue
            d = -dotcoef(j, k, J, u, v)
            iszero(d) && continue
            for (ir, jr, f) in L.t[j, u], (ic, jc, g) in R.t[k, v]
                w = rounded(scaled(d*f*g), 54)
                iszero(w) && continue
                @assert abs(w)<1<<55
                for (ia, ca) in zip(ir, jr), (ib, cb) in zip(ic, jc)
                    p = (ia-1)*b+ib
                    counts[p] += 1
                    push!(rows, p+s)
                    push!(cols, start+(ca-1)*R.ms[v]+cb)
                    push!(data, w)
                end
            end
        end
        @assert maximum(counts)<=9
    end
    dyadic(dropzeros!(sparse(rows, cols, data, n, n)))
end

function splitbasis(W, b, tau)
    starts = Int32[]
    offsets = Int32[0]
    Y = Float64[]
    count = 0
    for ((j, k), s) in W.spaces
        L = W.L.spectral[j]
        R = W.R.spectral[k]
        for (i, x) in enumerate(L.w), (h, y) in enumerate(R.w)
            d = x+y+6-b
            count += d > -1.00001
            d+tau>1e-7 || continue
            @assert d+tau<32
            push!(starts, s)
            # V is the transpose of the eigenvector matrix.
            append!(Y, vec(sqrt(d+tau)*(R.V[h, :]*L.V[i, :]')))
            push!(offsets, length(Y))
        end
    end
    (; starts, offsets, Y, count)
end

function certify(lib, M, b, tau, split)
    (; starts, offsets, Y)=split
    n = size(M, 1)
    h = length(starts)
    @assert 1<=h<=256 && n<=400000
    e, V, _ = partial(M, b, false)
    r = length(e)
    I, J, X = csr(M)
    if r>0
        res = zeros(2)
        @assert ccall(
            dlsym(lib, :columns),
            Cint,
            (Cint, Cint, P, P, P, P, P, P),
            n,
            r,
            I,
            J,
            X,
            e,
            V,
            res,
        )==1
    end
    out = zeros(4)
    S = zeros(h, h)
    @assert ccall(
        dlsym(lib, :schur),
        Cint,
        (Cint, Cint, Cint, Cdouble, P, P, P, P, P, P, P, Cint, Cdouble, P, P),
        n,
        r,
        h,
        b,
        I,
        J,
        X,
        V,
        starts,
        offsets,
        Y,
        54,
        0.002,
        out,
        S,
    )==1
    T = (S+S')*0.5
    @assert maximum(sum(abs, T; dims = 2))<128 && issymmetric(T)
    small = solve(lib, sparse(T), true)
    score = last(small.w)+0.0005+(sqrt(out[3])+0.00001)^2/(tau-0.0001)
    @assert score<0.99999
    e
end

function tracebounds(lib, L, R, betas)
    parts = [joint(L, R, J) for J in 0:(maximum(keys(L.ms))+maximum(keys(R.ms)))]
    @assert sum(W.n*W.deg for W in parts)==L.D*R.D
    @assert all(b->15<=b<=48, betas) && L.edges>=1 && R.edges>=1 && L.edges+R.edges<=4
    tau = 0.3
    top = first(first(proposal(jointmatrix(first(parts)), 1)))
    b = top-26/minimum(betas)
    @assert abs(b)<256
    count = 0
    vals = Tuple{Int,Vector{Float64}}[]
    for W in parts
        sp = splitbasis(W, b, tau)
        count += sp.count*W.deg
        isempty(sp.starts) && continue
        e = certify(lib, jointmatrix(W), b, tau, sp)
        println("Schur edges=$(L.edges + R.edges), J=$(W.J), retained $(length(e))")
        isempty(e) || push!(vals, (W.deg, e))
    end
    c = maximum(last(e) for (_, e) in vals)
    results = Dict()
    for beta in betas
        z = sum(d*mass(lib, e, beta, c) for (d, e) in vals)
        @assert big"0.99999"<z<100
        tail = exp(beta*(BigFloat(b)-c))*(count+L.D*R.D*exp(-BigFloat(beta)))
        err = big"1e-10"*beta+big"1e-11"
        results[beta] = (BigFloat(c), z*(1-err), (z+tail)*(1+err))
    end
    results
end

function schurgrid(lib, seed, betas)
    B = growhalf(lib, initialhalf(seed))
    C = growhalf(lib, B)
    z = tracebounds(lib, B, B, betas)
    vals = Dict(b=>Dict{Symbol,BigFloat}() for b in betas)
    for (k, H) in ((3, B), (4, C))
        for (b, (c, lo, hi)) in tracebounds(lib, H, C, betas)
            c0, lo0, hi0 = z[b]
            f = exp(b*(c-c0-big"4.7612463"*(k-2)))
            x = f*lo/hi0
            y = f*hi/lo0
            @assert 0.5<x<y<2
            if k==3
                vals[b][:lo] = x-big"1e-12"
                vals[b][:hi] = y+big"1e-12"
            else
                vals[b][:var] = y+big"1e-12"-vals[b][:lo]^2
            end
        end
    end
    vals
end
