# Track a transfer and its first derivative by balanced multiplication.
function dual_power(g, q, n)
    n==1 && return g.L.E[q], g.L.H[q]
    get!(g.powers, (q, n)) do
        a, b = halves(n)
        A, B = dual_power(g, q, a)
        C, D = dual_power(g, q, b)
        A*C, blend([B*C, A*D])
    end
end

function link_path(g, q, p)
    n, k = g.n, g.k
    memo = Dict{Int,Tuple}()
    function go(t)
        t==1 && return ((g.L.V[p, q], nothing), (nothing, nothing))
        get!(memo, t) do
            a, b = halves(t)
            X, Y = go(a)
            U, W = go(b)
            A, B = dual_power(g, p, a)
            C, D = dual_power(g, q, b)
            S = mix(n, k, (0, right(X, C)), (a, left(A, U)))
            R = mix(n, k, (0, right(Y, C)), (0, right(X, D)), (a, left(A, W)), (a+1, left(B, U)))
            S, R
        end
    end
    go(n-1)
end

major(z) = isnothing(z) ? big(0) : z.nm+z.rad
function majorants(g, q)
    get!(g.bounds, q) do
        P = BigInt[ONE]
        D = BigInt[0]
        for j in 1:(g.n-1)
            if ispow2(j) && j<=64
                A, B = dual_power(g, q, j)
                push!(P, major(A))
                push!(D, major(B))
            else
                push!(P, minimum(cm(P[i+1], P[j-i+1]) for i in 1:(j÷2)))
                push!(D, minimum(cm(D[i+1], P[j-i+1])+cm(P[i+1], D[j-i+1]) for i in 1:(j÷2)))
            end
        end
        P, D
    end
end

function off_diagonal(g, q, p)
    n, k = g.n, g.k
    C, J = single_link(g.L, q, p)
    if g.prune && min(q, p)>=2 && q!=p
        P, D = majorants(g, p)
        Q, H = majorants(g, q)
        v = major(g.L.V[p, q])
        u = cm(sum(cm(P[i], Q[n-i]) for i in 1:(n-1)), v)
        r = cm(sum(cm(P[i], H[n-i])+cm(D[i], Q[n-i]) for i in 1:(n-1)), v)
        a = cm(major(C), P[2])
        b = cm(major(C), D[2])+2major(J)
        norm = cm(cm(a, Q[2]), u)
        energy = cm(a, r)+cm(b, u)
        if max(norm, energy)*10^9<=ONE
            return (F(0), norm//ONE), (F(0), energy//ONE)
        end
    end
    z0 = (F(0), F(0))
    isnothing(C) && isnothing(J) && return z0, z0
    S, T = link_path(g, q, p)
    realpart(r, X) = first(mix(n, k, (r, X); both = false))
    P1 = realpart(1, S)
    pair = 2 .* paired(J, P1)
    isnothing(C) && return z0, pair
    B = C*g.L.E[p]
    z = paired(g.L.E[q]*B, P1)
    w = paired(C*g.L.H[p], realpart(2, S)) .+ paired(B, realpart(1, T)) .+ pair
    z, w
end

function charge_energy(L, n, k, prune)
    @assert n>=4 && iseven(n) && isodd(k)
    g = (;
        L,
        n,
        k,
        prune,
        powers = Dict{PairKey,Tuple{Ball,Ball}}(),
        bounds = Dict{Int,Tuple{Vector{BigInt},Vector{BigInt}}}(),
    )
    Z = (F(0), F(0))
    W = (F(0), F(0))
    for q in sort(collect(keys(L.E)))
        C, J = joint_link(L, q)
        Z = Z .+ paired(C, first(dual_power(g, q, n)))
        W = W .+ paired(J, first(dual_power(g, q, n-2)))
        for p in L.neighbors[q]
            z, w = off_diagonal(g, q, p)
            Z = Z .+ z
            W = W .+ w
        end
        println("Length ", n, ", momentum ", k, ", channel ", q)
        flush(stdout)
    end
    z, e = Z
    w, h = W
    @assert z>e
    mu = w/z
    mu+11248*n//10^6, (h+e*abs(mu))/(z-e)
end

function verify_twists(root, lengths)
    dir = joinpath(root, "twists")
    rows = readjson(joinpath(dir, "bounds.json"))
    @assert length(rows)==4
    for (k, name) in ((3, "trial121_k3.json"), (1, "trial137_256.json"))
        L = links(readjson(joinpath(dir, name)))
        for n in lengths
            row = only(filter(r->r.length==n && r.k==k, rows))
            @assert row.trial==name && row.prune
            @assert occursin(r"^0\.[0-9]{8}$", row.upper)
            upper = parse(Int, row.upper[3:end])//10^8
            x, r = charge_energy(L, n, k, row.prune)
            @assert x+r<=upper
            println("Verified length ", n, ", momentum ", k, ", upper ", upper)
        end
    end
end
