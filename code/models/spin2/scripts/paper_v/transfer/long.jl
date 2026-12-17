# Spectrum generation for the long periodic MPS. The output follows the
# per-sector schema consumed by the exact rational moment calculation.
function trial686(dir)
    f=readtrial(dir, "trial")
    @assert collect(f.m)==mult
    h = reduce(vcat, [fill(j, mult[j+1]) for j in spins686])
    X = zeros(length(h), length(h))
    n = 0
    for i in eachindex(h), j in eachindex(h)
        2 in spins(h[i], h[j]) || continue
        n += 1
        z = f.z[n]
        @assert z isa Int && -(1<<53)<z<1<<53
        X[i, j] = z*2.0^-51
    end
    @assert n==length(f.z) && X'==X .* parity.(h .+ h')
    X
end

function metadata(q, p)
    @assert q in 0:12 && p in (-1, 1)
    meta = Int32[]
    for i in spins686, k in i:6
        q in spins(i, k) || continue
        for a in indices(i), b in indices(k)
            a<b || (a==b && p==1) || continue
            append!(meta, (i, k, a-1, b-1, a==b ? 0 : p*parity(i+k)))
        end
    end
    reshape(meta, 5, :)
end

function longmatrix(lib, X, meta, q)
    n = size(meta, 2)
    @assert 0<n<=10000
    M = zeros(n, n)
    G = zeros(UInt128, 7, 7, 7, 7)
    for i in spins686, k in spins686, j in spins686, l in spins686
        q in spins(i, k) && q in spins(j, l) && 2 in spins(i, j) && 2 in spins(k, l) || continue
        G[l+1, j+1, k+1, i+1]=pack(channel(i, k, j, l, 2, q))
    end
    Xt = copy(transpose(X))
    r = ccall(
        dlsym(lib, :build),
        Cdouble,
        (Cint, Cint, Cint, P, P, P, P),
        n,
        length(mult),
        size(X, 1),
        meta,
        Xt,
        G,
        M,
    )
    @assert 0<r<1e-12 && issymmetric(M) && fm(M)<99
    M, r
end

function roots(lib, M)
    n = size(M, 1)
    z, V = n<128 ? eigen(Symmetric(M)) : proposal(M, 48, :LM)
    xs = sort(unique([0.648; 0.719; filter(t->0.648<t<0.719, abs.(z))]))
    d, j = maximum((x, j) for (j, x) in enumerate(diff(xs)))
    tau = xs[j]+0.5*d
    ids = findall(>(tau), abs.(z))
    z = z[ids]
    V = V[:, ids]
    @assert length(z)<=256 && all(x->abs(x)<1.001, z) && all(v->fm(v)<1.001, eachcol(V))
    Vt = copy(transpose(V))
    for s in (-1, 1)
        H = s*(M-(V .* z')*V')
        H[diagind(H)].+=tau
        # Upper triangle in Julia's column-major order represents the
        # row-major lower triangle expected by the native residual kernel.
        A = Matrix(cholesky!(Symmetric(H)).U)
        @assert istriu(A) && all(v->fm(v)<3, eachcol(A))
        err = ccall(
            dlsym(lib, :test),
            Cdouble,
            (Cint, Cint, P, P, P, P, Cdouble, Cint),
            n,
            length(z),
            M,
            A,
            Vt,
            z,
            tau,
            s,
        )
        @assert 0<=err<3e-7
    end
    tau+1e-6, z, V
end

function applytransfer(lib, M, V)
    n, k = size(V)
    @assert n<=10000 && k<=256 && size(M)==(n, n)
    W = zeros(UInt128, n, k)
    ccall(dlsym(lib, :apply), Cvoid, (Cint, Cint, P, P, P), n, k, M, V, W)
    unpack.(W)
end

function extended_dot(x, y)
    @assert length(x)==length(y)<=10000
    Float64(dot(BigFloat.(x), BigFloat.(y)))
end

function isolated(lib, M, r, V, z, cut)
    n, k = size(V)
    MV = applytransfer(lib, M, V)
    map(1:k) do j
        x = z[j]
        v = V[:, j]
        vn = abs(extended_dot(v, v)-1)+3e-15
        err = fm(MV[:, j]-BigFloat(x)*BigFloat.(v))+r+1.6e-19*n*100
        rho = 1.01*err+1e-18
        gap = minimum((abs(x-z[i]) for i in 1:k if i!=j); init = abs(x)-cut)-2e-9
        ev = 1.01*(vn+1.42*rho/gap)
        @assert vn<1e-8 && rho<9.99e-10 && gap>1e-8 && ev<0.0001
        rho, ev, gap
    end
end

function action(lib, q, meta, V, parts, square)
    n, r = size(V)
    @assert size(meta)==(5, n) && 1<=r<=256 && length(parts)<=25
    blocks = Dict(
        (i, k)=>zeros(UInt128, mult[k+1], mult[i+1], r) for i in spins686 for
        k in spins686 if q in spins(i, k)
    )
    dest = Dict(key=>zero(a) for (key, a) in blocks)
    t = sqrt(BigFloat(0.5))
    for (row, (i, k, a, b, z)) in enumerate(eachcol(meta))
        a += 1-start[i+1]
        b += 1-start[k+1]
        v = BigFloat.(V[row, :])
        if iszero(z)
            blocks[i, k][b, a, :] = pack.(v)
        else
            blocks[i, k][b, a, :] = pack.(t*v)
            blocks[k, i][a, b, :] = pack.((t*z)*v)
        end
    end
    bnorm = err=0.0
    for (s, A, other) in parts
        B = square ? A : other
        for ((i, k), Y) in dest, ((j, l), T) in blocks
            haskey(A, (i, j)) && haskey(B, (k, l)) || continue
            a = A[i, j]
            b = B[k, l]
            w = channel(i, k, j, l, s, q)
            c = abs(Float64(w))
            mag = (a.f+a.r)*(b.f+b.r)
            bnorm += mag*(c+3e-19)
            err += 3e-19*mag+c*((a.f+a.r)*b.r+a.r*b.f)
            iszero(w) && continue
            weightbuf = [pack(w)]
            ccall(
                dlsym(lib, :little),
                Cvoid,
                (Cint, Cint, Cint, Cint, Cint, P, P, P, P, P),
                mult[i+1],
                mult[k+1],
                mult[j+1],
                mult[l+1],
                r,
                weightbuf,
                a.native,
                b.native,
                T,
                Y,
            )
        end
    end
    result = zeros(BigFloat, n, r)
    for (row, (i, k, a, b, z)) in enumerate(eachcol(meta))
        a += 1-start[i+1]
        b += 1-start[k+1]
        v = unpack.(dest[i, k][b, a, :])
        result[row, :] = iszero(z) ? v : t*(v+z*unpack.(dest[k, i][a, b, :]))
    end
    result, (err+1e-16*bnorm+1e-100)*1.01, 1.001*bnorm+1e-100
end

function deflated(M, V, z, B)
    T = Float64.(B)
    R = V'*T
    D = z' .- z
    D[diagind(D)].=Inf
    X = V*(R ./ D)
    H = T-V*R
    Y = H ./ z'
    for _ in 1:72
        W = M*Y
        Y = (H+W-V*(V'*W)) ./ z'
    end
    X+Y
end

function sector(lib, X, clusters, q, p)
    meta = metadata(q, p)
    n = size(meta, 2)
    n==0 && return (; n)
    M, r = longmatrix(lib, X, meta, q)
    cut, z, V = roots(lib, M)
    println("q=$q parity=$p n=$n retained=$(length(z))")
    isempty(z) && return (; n, cut, modes = [])
    extra = isolated(lib, M, r, V, z, cut)
    if isnothing(clusters[])
        clusters[] = triples(X)
    end
    pairs, triple = clusters[]
    B, eB, fB = action(lib, q, meta, V, pairs, false)
    C, eC, fC = action(lib, q, meta, V, pairs, true)
    D, eD, fD = action(lib, q, meta, V, triple, false)
    Y = deflated(M, V, z, B)
    MY = applytransfer(lib, M, Y)
    modes = map(eachindex(z)) do i
        rho, ev, g = extra[i]
        v = V[:, i]
        function sandwich(Z, eZ, fZ)
            extended_dot(v, Z[:, i]), 1.01*(2.01*ev*fZ+eZ+2e-15*fm(Z[:, i])+1e-100)
        end
        b, eb = sandwich(B, eB, fB)
        c, ec = sandwich(C, eC, fC)
        d, ed = sandwich(D, eD, fD)
        y = Y[:, i]
        h = fm(y)
        @assert h<1e6
        rhs = B[:, i]-BigFloat(b)*BigFloat.(v)
        left = BigFloat(z[i])*BigFloat.(y)-MY[:, i]
        er = 1.01*(ev*(fB+abs(b))+eb+eB+5e-18*(fB+1))
        el = 1.01*(rho+r+1.6e-19*n*100+2e-18)*h
        defect = 1.01*(fm(rhs-left)+er+el+1e-18)
        u = extended_dot(y, 2*rhs-left)
        eu = 1.01*(defect^2/g+h*(2*er+el+5e-15*(fm(rhs)+fm(left)))+1e-100)
        row = [(z[i], rho), (b, eb), (c, ec), (d, ed), (u, eu)]
        @assert all(isfinite(a) && isfinite(e) && e>=0 for (a, e) in row)
        row
    end
    (; n, cut, modes, norms = [fB, fC, fD])
end

function longstage(lib, dir, out, sectors)
    @assert !isempty(sectors) && all(in(0:12), sectors) && allunique(sectors)
    mkpath(out)
    X = trial686(dir)
    clusters = Ref{Any}(nothing)
    for q in sectors, p in (1, -1)
        path = joinpath(out, "$(q)_$p.json")
        ispath(path) && error("Will not replace existing spectrum $path")
        record = sector(lib, X, clusters, q, p)
        JSON3.write(path, record)
    end
    println("Regenerated angular momenta $sectors in $out")
end
