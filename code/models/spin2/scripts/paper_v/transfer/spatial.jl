# Spatial transfer trials. Signed squares avoid all irrational arithmetic
# until the final integer square root of the reduced coefficient.
const sixcache = Dict{NTuple{6,Int},Q}()
fac(n) = factorial(big(n))
function six(a, b, c, d, e, f)
    get!(sixcache, (a, b, c, d, e, f)) do
        ds = one(Q)
        lo = Int[]
        for (i, j, k) in ((a, b, c), (a, e, f), (d, b, f), (d, e, c))
            k in spins(i, j) || return zero(Q)
            s = i+j+k
            push!(lo, s)
            ds *= (fac(s-2i)*fac(s-2j)*fac(s-2k))//fac(s+1)
        end
        hi = (a+b+d+e, a+c+d+f, b+c+e+f)
        zsum = zero(Q)
        for z in maximum(lo):minimum(hi)
            den = prod(fac(z-i) for i in lo)*prod(fac(i-z) for i in hi)
            zsum += (parity(z)*fac(z+1))//den
        end
        zsum*abs(zsum)*ds
    end
end
red(a, b, u, c, v, l) = parity(a+b+v+l)*(2u+1)*(2v+1)*six(a, u, b, v, c, l)
dotcoef(a, b, u, c, d) = parity(b+c+u)*six(a, b, u, d, c, 1)
scaled(x) = sign(numerator(x))*isqrt((abs(numerator(x))<<200)÷denominator(x))
rounded(y, n) = Int(sign(y)*((abs(y)+(big(1)<<(n-1)))>>n))

const coefcache = Dict{NTuple{11,Int},BigInt}()
function factor(a, b, u, c, v, w, z, J, side, k, h)
    get!(coefcache, (a, b, u, c, v, w, z, J, side, k, h)) do
        if k==0
            return scaled(-dotcoef(a, b, u, c, v)/h)
        elseif k<0
            l = -k
            return scaled(red(a, b, u, c, v, l)*red(u, w, J, v, z, l)/h)
        end
        t = red(a, b, u, c, v, 1)*parity(side*(a+c-u-v))*30*dotcoef(u, w, J, v, z)
        k==2 && (t *= red(2, 2, w, 2, z, 1)*parity(side*(w+z)))
        scaled(-t/h)
    end
end

function tensors(sp, l, vec)
    t = [Dict{Int,Int}() for _ in sp]
    n = 0
    for a in eachindex(sp), b in a:length(sp)
        l in spins(sp[a], sp[b]) || continue
        n += 1
        z = vec[n]
        @assert z isa Int && -(128<<42)<z<128<<42
        t[a][b] = z
        t[b][a] = z*parity(sp[a]-sp[b])
    end
    @assert n==length(vec)
    t
end

function inputs(seed, maxdim = 150)
    sp = collect(seed.spins)
    q = collect(seed.q)
    beta = seed.beta
    @assert beta isa Int && 1<=beta<=48
    @assert length(sp)==length(q) && all(j->j isa Int && 0<=j<=8, sp)
    @assert all(z->z isa Int && -(128<<42)<z<128<<42, q)
    dim = sum(2j+1 for j in sp)
    @assert dim<=maxdim
    x = Dict(
        h=>tensors(sp, h==2 ? 2 : 1, seed[name]) for
        (h, name) in enumerate((:X1, :X2, :W, :Wp)) if haskey(seed, name)
    )
    for z in values(x)
        @assert sum(big(v)^2 for row in z for v in values(row))<(big(8192)<<84)
    end
    (; sp, t = tensors(sp, 1, seed.T), q, beta, x, dim)
end

struct Table
    sp::Vector{Int}
    k::Int
    J::Int
    p::Int
    index::Dict{NTuple{4,Int},NTuple{3,Int}}
    n::Int
end

function table(sp, k, J, p)
    idx = Dict{NTuple{4,Int},NTuple{3,Int}}()
    n = 0
    for a in eachindex(sp),
        b in a:length(sp),
        u in spins(sp[a], sp[b]),
        w in (0:0, 2:2, 0:4)[k+1]

        J in spins(u, w) || continue
        s = parity(sp[a]+sp[b]-u+(k==2 ? w : 0))*p
        a==b && s<0 && continue
        n += 1
        idx[a, b, u, w] = (n, 1, a==b ? 1 : 2)
        a!=b && (idx[b, a, u, w]=(n, s, 2))
    end
    Table(sp, k, J, p, idx, n)
end

function matrix(T, W, vec; q = nothing, l = nothing)
    (; sp, k, J)=T
    rows = [Dict{Int,Int}() for _ in 1:T.n]
    counts = zeros(Int, T.n)
    for ((a, b, u, w), (i, s, h)) in T.index
        function add(j, x)
            counts[i] += 1
            @assert counts[i]<=1024
            rows[i][j] = Base.checked_add(get(rows[i], j, 0), x)
        end
        if isnothing(l)
            d = q[a]+q[b]+(k==2 ? ((6-w*(w+1)÷2)<<42) : 0)
            add(i, (d<<4)÷h)
        end
        if !isnothing(l)
            for (c, y) in vec[a], v in spins(sp[c], sp[b])
                key = (c, b, v, w)
                abs(v-u)<=l && haskey(W.index, key) || continue
                j, t, g = W.index[key]
                f = factor(sp[a], sp[b], u, sp[c], v, w, W.J, J, 0, -l, h*g)
                iszero(f) || add(j, rounded(f*y*s*t, 96))
            end
        elseif k==0
            for (c, x) in vec[a], (d, y) in vec[b]
                key = (c, d, u, w)
                haskey(W.index, key) || continue
                j, t, g = W.index[key]
                f = factor(sp[a], sp[b], u, sp[c], sp[d], 0, 0, 0, 0, 0, h*g)
                iszero(f) || add(j, rounded(f*x*y*s*t, 138))
            end
        else
            for side in 0:1
                aa, bb = side==1 ? (b, a) : (a, b)
                for (c, x) in vec[aa], v in spins(sp[c], sp[bb])
                    abs(v-u)<=1 || continue
                    for z in (k==1 ? (2:2) : (max(0, w-1):min(4, w+1)))
                        key = side==1 ? (a, c, v, z) : (c, b, v, z)
                        J in spins(v, z) && haskey(W.index, key) || continue
                        j, t, g = W.index[key]
                        f = factor(sp[aa], sp[bb], u, sp[c], v, w, z, J, side, k, h*g)
                        iszero(f) || add(j, rounded(f*x*s*t, 96))
                    end
                end
            end
        end
    end
    I, Jj, X = Int[], Int[], Float64[]
    col = zeros(Int, W.n)
    for (i, row) in enumerate(rows)
        @assert sum(abs, values(row); init = Int128(0))<256<<46
        for (j, x) in row
            iszero(x) && continue
            @assert abs(x)<1<<53
            col[j] += abs(x)
            @assert col[j]<256<<46
            push!(I, i)
            push!(Jj, j)
            push!(X, x*2.0^-46)
        end
    end
    A = sparse(I, Jj, X, T.n, W.n)
    @assert !isnothing(l) || issymmetric(A)
    A
end

# A transpose in CSC order is CSR for the native checks. Materialize all
# arrays, including zero-based pointers, to keep them alive across ccall.
function csr(A)
    B = copy(transpose(A))
    Int32.(B.colptr .- 1), Int32.(B.rowval .- 1), B.nzval
end
const P = Ptr{Cvoid}

function solve(lib, A, small; maxrow = 512)
    n = size(A, 1)
    @assert issymmetric(A) && n<=(small ? 1300 : 5000)
    I, J, X = csr(A)
    @assert maximum(diff(I))<=maxrow
    w, U = eigen!(Symmetric(Matrix(A)); alg = LinearAlgebra.DivideAndConquer())
    V = copy(transpose(U))
    @assert issorted(w) && maximum(abs, w)<256 && maximum(abs, V)<1.01
    res = zeros(2)
    @assert ccall(
        dlsym(lib, :verify),
        Cint,
        (Cint, Cint, P, P, P, P, P, P),
        small,
        n,
        I,
        J,
        X,
        w,
        V,
        res,
    )==1
    @assert res[1]<(small ? 4e-22 : 1e-18) && res[2]<(small ? 4e-22 : 1e-16)
    (; w, V, res)
end

# Candidate eigenvectors only. No acceptance criterion uses solver convergence.
function proposal(A, r, which = :LR)
    n = size(A, 1)
    x = sin.(0.734*(0:(n-1)) .+ 1.4)
    e, V, _ = eigsolve(
        A,
        x,
        r,
        which;
        issymmetric = true,
        tol = 1e-14,
        krylovdim = min(n, max(24, 2r+4)),
    )
    ids = sortperm(e[1:r])
    e[ids], reduce(hcat, V[ids])
end

function partial(A, cut, thin, beta = 0)
    n = size(A, 1)
    r = thin ? min(n, 8) : min(7, n-1)
    margin = thin ? 0.2 : 0.19
    while true
        dense = n<160 || (thin ? r>=min(400, n÷2) : r>64)
        @assert !dense || thin || n<2000
        e, U = dense ? eigen!(Symmetric(Matrix(A))) : proposal(A, r)
        isnothing(cut) && (cut=last(e)-42/beta)
        if dense || first(e)<cut-margin
            idx = findall(>=(cut-margin), e)
            V = copy(transpose(U[:, idx]))
            w = e[idx]
            @assert issorted(w) && length(w)<=(thin ? 400 : 64)
            @assert abs(cut)<256 &&
                    maximum(abs, w; init = 0.0)<256 &&
                    maximum(abs, V; init = 0.0)<1.01
            return w, V, cut
        end
        r *= 2
    end
end

function gridblock(lib, T, s, cut)
    A = matrix(T, T, s.t; q = s.q)
    if T.k<2 || s.beta<=7
        r = solve(lib, A, T.k<2)
        if s.beta>7
            @assert r.res[1]<1.6e-24 && r.res[2]<4e-24
        end
        return (; T, w = r.w, V = T.k<2 ? r.V : nothing), cut
    end
    n = T.n
    I, J, X = csr(A)
    @assert n<=5000 && maximum(diff(I))<=512
    w, V, cut = partial(A, cut, true, s.beta)
    res = zeros(2)
    @assert ccall(
        dlsym(lib, :thin),
        Cint,
        (Cint, Cint, Cdouble, P, P, P, P, P, P),
        n,
        length(w),
        cut,
        I,
        J,
        X,
        w,
        V,
        res,
    )==1
    @assert maximum(res)<4e-22
    (; T, w, V = nothing), cut
end

mass(lib, e, b, c) =
    BigFloat(ccall(dlsym(lib, :mass), Cdouble, (Cint, Cint, Cdouble, P), length(e), b, c, e))

function gridvalues(lib, tabs, b, x, modes)
    C = maximum(last(t.w) for t in tabs if !isempty(t.w))
    z = sum((2t.T.J+1)*mass(lib, t.w, b, C) for t in tabs)
    @assert z>=big"0.99999" && length(tabs)<=50
    y = Dict{Int,BigFloat}()
    for key in modes
        twist = key>=3
        l = twist ? 1 : key
        total = BigFloat(0)
        for t in tabs
            b*(C-last(t.w))>61 && continue
            T = t.T
            for u in tabs
                W = u.T
                l in spins(T.J, W.J) && !(twist && T.J==W.J) || continue
                A = matrix(T, W, x[key]; l)
                nnz(A)==0 && continue
                I, J, X = csr(A)
                r = ccall(
                    dlsym(lib, :kubo),
                    Cdouble,
                    (Cint, Cint, Cint, Cint, Cdouble, P, P, P, P, P, P, P),
                    twist,
                    T.n,
                    W.n,
                    b,
                    C,
                    I,
                    J,
                    X,
                    t.w,
                    t.V,
                    u.w,
                    u.V,
                )
                @assert isfinite(r)
                v = parity(l)*T.p*W.p*BigFloat(r)
                if twist
                    v *= BigFloat(parity(T.J)*(min(T.J, W.J)+1))/((2T.J+1)*(2W.J+1))
                end
                total += v
            end
        end
        y[key] = total
    end
    (; c = BigFloat(C), z, y)
end

function grid(lib, rows; variance = true)
    s = first(rows)
    @assert all(t->(s.sp, s.t, s.q, s.dim)==(t.sp, t.t, t.q, t.dim), rows)
    modes = s.beta<=7 ? (1:4) : (2:4)
    base = Dict()
    bounds = Dict(t.beta=>Dict{Any,BigFloat}() for t in rows)
    for k in 0:(variance ? 2 : 1)
        tabs = []
        cut = nothing
        for J in 0:(2maximum(s.sp)+2k), p in (1, -1)
            T = table(s.sp, k, J, p)
            T.n==0 && continue
            t, cut = gridblock(lib, T, s, cut)
            push!(tabs, t)
        end
        println("Spatial β=$(s.beta), k=$k, $(length(tabs)) blocks checked")
        @assert sum((2t.T.J+1)*t.T.n for t in tabs)==s.dim^2*5^k
        for t in rows
            b = t.beta
            r = gridvalues(lib, tabs, b, t.x, k==2 ? () : modes)
            if k==0
                base[b] = r
                continue
            end
            isnothing(cut) || @assert b*(r.c-BigFloat(cut))>big"41.9"
            f = exp(b*(r.c-base[b].c-k*big"4.7612463"))
            m = f*r.z/base[b].z
            @assert 0<m<2
            row = bounds[b]
            if k==1
                row[:lo] = m-big"1e-8"
                row[:hi] = m+big"1e-8"
                for h in modes
                    y0 = base[b].y[h]
                    y = r.y[h]
                    a = big"1.1e-5"
                    @assert y0>a*base[b].z && parity(h)*y>a*r.z
                    if b<=7
                        @assert min(y0, abs(y))>big"0.001"
                        @assert all(v->big"0.001"<v<big"1.5", (y0/base[b].z, abs(y)/r.z))
                    end
                    row[h] = f*(abs(y)-a*r.z)/(y0+a*base[b].z)
                end
            else
                row[:var] = m+big"1e-7"-row[:lo]^2
            end
        end
    end
    bounds
end

include("limits.jl")
function spatialstage(lib, dir, betas)
    @assert !isempty(betas) && all(in(keys(limits)), betas)
    rows=Dict(b=>inputs(readtrial(dir, "seed$b")) for b in betas)
    @assert all(b==s.beta for (b, s) in rows)
    results = Dict()
    for b in filter(<=(10), betas)
        merge!(results, grid(lib, [rows[b]]))
    end
    higher = sort(filter(>=(15), betas))
    if !isempty(higher)
        merge!(results, grid(lib, [rows[b] for b in higher]; variance = false))
        for (seed, group) in (("ky15", [15]), ("ky25", [22, 26, 28, 32, 48]))
            ids = intersect(group, higher)
            isempty(ids) && continue
            vals = schurgrid(lib, readtrial(dir, seed), union(ids, [first(group)]))
            for b in ids
                merge!(results[b], vals[b])
            end
        end
    end
    for b in betas
        for (key, t) in zip((:lo, :hi, :var, 2, 3, 4, 1), split(limits[b]))
            val = results[b][key]
            threshold = parse(BigFloat, t)
            @assert key in (:hi, :var) ? val<threshold : val>threshold
        end
        println("Spatial checks passed at β=$b")
    end
end
