# Integer cone certificate for E E*. Floating point proposes the positive matrices.
function pd(X)
    @assert issymmetric(X)
    prev = big(1)
    while !isempty(X)
        pivot = X[1, 1]
        pivot>0 || return false
        T = pivot*X[2:end, 2:end]-X[2:end, 1:1]*X[1:1, 2:end]
        @assert all(iszero, T .% prev)
        X = div.(T, prev)
        prev = pivot
    end
    true
end

function check_op(m, X, n)
    d = collect(1:2:(2length(m)-1))
    D = lcm(d)
    denom = big(D)<<94
    function step(A, x, f)
        L = [
            sum(transpose(x[i, k])*A[i+1]*x[i, k] for i in indices(m) if haskey(x, (i, k)))*f[k+1]
            for k in indices(m)
        ]
        [
            sum(x[i, k]*L[k+1]*transpose(x[i, k]) for k in indices(m) if haskey(x, (i, k)))*f[i+1]
            for i in indices(m)
        ]
    end
    y = Dict(key=>B ./ (1<<47) for (key, B) in X)
    x = Dict(key=>big.(B) for (key, B) in X)
    A = [Matrix{Float64}(I, u, u) for u in m]
    for j in 1:500
        A = [(V+transpose(V))*0.5 for V in step(A, y, 5 ./ d)]
        iszero(j%20) || continue
        B = [round.(BigInt, ldexp.(U, 80)) for U in A]
        C = step(B, x, div.(5D, d))
        if all(pd(U) && pd(denom^2*1001*U-1000*V) for (U, V) in zip(B, C))
            @assert 100*big(1001)^n<121*big(1000)^n
            return
        end
    end
    error("Could not certify transfer norm")
end


# The signed transpose involution commutes with the exact transfer.
# Mixed orbits require a factor √2 or 1/√2, rounded on the dyadic grid.
function split_block(m, q, K, h)
    r, N = regions(m, q)
    p = zeros(Int, N)
    signs = zeros(Int, N)
    for ((i, k), a) in r
        for x in 1:m[i+1], y in 1:m[k+1]
            p[a[(x-1)*m[k+1]+y]] = r[k, i][(y-1)*m[i+1]+x]
        end
        signs[a].=parity(i+k)
    end
    @assert p[p]==1:N
    a = [i for i in 1:N if i<p[i] || (i==p[i] && signs[i]==h)]
    isempty(a) && return nothing
    moving = findall(a .!= p[a])
    fixed = findall(a .== p[a])
    sigma = h .* signs[a]
    sigma[fixed].=0
    s = isqrt(Int128(2)<<120)
    out = empty(K)
    for (key, V) in K
        X = V.x[a, a]+V.x[a, p[a]] .* transpose(sigma)
        for (u, v, shift) in ((moving, fixed, 60), (fixed, moving, 61))
            for i in u, j in v
                X[i, j] = near(s*X[i, j], shift)
            end
        end
        e = V.e
        er = upscale(uproot(2*length(fixed)*length(moving)), R+e)
        if maximum(abs, X)>1<<53
            X .= (X .+ 1) .>> 1
            e+=1
            er+=quant(1, e, length(X))
        end
        out[key] = Ball(X, e, 2*V.rad+er)
    end
    out
end


function simplify(K, k)
    A = Dict((l+1, j)=>a for ((l, j), a) in K)
    for j in 1:k, i in 1:j
        haskey(A, (i, j)) || continue
        Q = pop!(A, (i, j))
        # C ← C + (C-I)Q must retain the old Q² term.
        for ((p, r), B) in push!(collect(A), (i, j)=>Q)
            r+j<=k || continue
            key = (i+p, r+j)
            t = B*Q
            A[key] = haskey(A, key) ? add([A[key], t]) : t
        end
    end
    @assert length(A)==k+1
    [A[j+1, j] for j in 0:k]
end


# Balanced evaluation. Bound the trace both by direct propagation and by
# moving a local rounding term to the front of the trace via cyclicity.
halves(r) = (r÷2, r-r÷2)
coef(a, b, j) = sum(cm(a[i+1], b[j-i+1]) for i in 0:j)
function balanced(T, n)
    k = length(T)-1
    @assert n>=k+2
    need = Dict{Int,Int}()
    function request(r, d)
        get(need, r, -1)>=d && return
        need[r] = d
        r>1 && foreach(a->request(a, d), halves(r))
    end
    pairs = [halves(n-j) for j in 0:k]
    for j in 0:k, r in pairs[j+1]
        request(r, j)
    end
    usage = Dict(r=>0 for r in keys(need))
    for r in keys(need)
        r==1 && continue
        for a in halves(r)
            usage[a]+=1
        end
    end
    for pair in pairs, a in pair
        usage[a]+=1
    end
    powers = Dict(1=>center.(T))
    norms = Dict(1=>[z.nm for z in T])
    err = Dict(1=>[z.rad for z in T])
    loc = copy(err)
    function release(s)
        usage[s]-=1
        usage[s]==0 && delete!(powers, s)
    end
    for r in sort(collect(keys(need)))
        r==1 && continue
        d = need[r]
        a, b = halves(r)
        U = [add([powers[a][i+1]*powers[b][j-i+1] for i in 0:j]) for j in 0:d]
        powers[r] = center.(U)
        norms[r] = [z.nm for z in U]
        loc[r] = [U[i+1].rad+coef(err[a], err[b], i) for i in 0:d]
        err[r] = [loc[r][i+1]+coef(err[a], norms[b], i)+coef(norms[a], err[b], i) for i in 0:d]
        release(a)
        release(b)
    end
    M = Dict{Int,Vector{BigInt}}()
    for r in 1:(n-1)
        M[r] = BigInt[]
        for j in 0:k
            u = BigInt[coef(M[a], M[r-a], j) for a in 1:(r÷2)]
            if haskey(norms, r) && j<length(norms[r])
                push!(u, norms[r][j+1]+err[r][j+1])
            end
            push!(M[r], minimum(u))
        end
    end
    function trace_error(a, b, j)
        t = coef(loc[a], M[b], j)
        a==1 && return t
        x, y = halves(a)
        t+trace_error(x, y+b, j)+trace_error(y, x+b, j)
    end
    result = Tuple{F,F}[]
    for j in 0:k
        a, b = pairs[j+1]
        z = F(0)
        for i in 0:j
            t, e = pairing(powers[a][i+1], powers[b][j-i+1])
            @assert e==0
            z+=t
        end
        naive = coef(err[a], norms[b], j)+coef(norms[a], err[b], j)
        cycled = trace_error(a, b, j)+trace_error(b, a, j)
        rad = coef(err[a], err[b], j)+min(naive, cycled)
        fac = n*factorial(j)//(n-j)
        push!(result, (z*fac, rad//ONE*fac))
        release(a)
        release(b)
    end
    @assert isempty(powers)
    result
end

function medium_moments(m, q, K, n)
    ret = fill((F(0), F(0)), 7)
    for h in (1, -1)
        H = split_block(m, q, K, h)
        isnothing(H) && continue
        z = balanced(simplify(H, 6), n)
        for j in eachindex(ret)
            ret[j] = ret[j] .+ z[j]
        end
    end
    ret
end
