# The first-order and second-order proposals apply the lowering operator
# at a site. Allow every charge-compatible entry to vary after this start.
function initial_charges(t, n, k, X, rho)
    tpl = Tr.templates(t)
    P = Tr.tensors(tpl, [sqrt(5)*X[i, j] for (i, j) in tpl.pairs])
    T = k == 0 ? Float64 : ComplexF64
    b = k == 0 ? 3 : 2
    m = last.(tpl.labels)
    d = m .- m'
    D = tpl.D
    ch = Dict(q => findall(==(q), d) for q in unique(d))
    A = [zeros(T, D, D) for i in 1:5, j in 1:b]
    for i in 1:5
        A[i, 1] .= P[i]
    end
    for j in 2:b, i in 1:4
        A[i, j] .= A[i+1, j-1]*sqrt(6-(i-3)*(i-2))/(j-1)
    end
    density = reduce(vcat, [fill(r, 2j+1) for (j, r) in zip(t, rho)])
    entries = Tuple{Int,Int,Float64}[]
    for i in 1:5, j in 1:b
        a = LinearIndices(A)[i, j]
        for c in 1:D, r in 1:D
            d[r, c] == i-4+j || continue
            x = LinearIndices(d)[r, c]
            push!(entries, (a, x, 1/(density[r]*density[c])^0.25))
        end
    end
    return F.Trial(n, k, b, ch, A), entries, m
end

const SiteTerm = Tuple{Int,Int,Int,Int,Int,Float64}

# The code d=2 represents the identity. The other three choices describe
# a single factor of the physical spin exchange in the magnetic basis.
function prepare(g, d)
    terms = Dict{Tuple{Int,Int},Vector{SiteTerm}}()
    A = g.matrices
    for (q, cols) in g.sectors, b in F.masks(g)
        u = q+F.delta(g, b)+(d == 2 ? 0 : d)
        haskey(g.sectors, u) || continue
        rows = g.sectors[u]
        t = get!(terms, (q, b), SiteTerm[])
        for j in 1:5
            i = d == 2 ? j : j+d
            1 <= i <= 5 || continue
            z = d == 2 ? 1.0 : d == 0 ? Float64(j-3) : sqrt((6-(j-3)*(i-3))*0.5)
            iszero(z) && continue
            a = LinearIndices(A)[i, 1+b%g.base]
            h = LinearIndices(A)[j, 1+b÷g.base]
            for (s, c) in enumerate(cols), (r, w) in enumerate(rows)
                p = LinearIndices(A[a])[w[1], c[1]]
                l = LinearIndices(A[h])[w[2], c[2]]
                push!(t, ((s-1)*length(rows)+r, a, h, p, l, z))
            end
        end
    end
    return terms
end

function assemble(g::F.Trial{T}, terms, d) where T
    A = g.matrices
    W = Dict{Tuple{Int,Int},Matrix{T}}()
    for ((q, b), t) in terms
        u = q+F.delta(g, b)+(d == 2 ? 0 : d)
        Z = zeros(T, length(g.sectors[u]), length(g.sectors[q]))
        for (k, a, h, p, l, z) in t
            Z[k] += A[a][p]*conj(A[h][l])*z
        end
        W[q, b] = Z
    end
    return W
end

# Adjoint convention dE = Re sum G_ij dA_ij. Complex conjugation
# occurs only on the bra, so matrix products below use plain transposes.
function pullsite!(G, g, terms, dW)
    A = g.matrices
    for (key, t) in terms
        W = dW[key]
        for (k, a, h, p, l, z) in t
            x = W[k]*z
            G[a][p] += x*conj(A[h][l])
            G[h][l] += conj(x*A[a][p])
        end
    end
end

function phases(g::F.Trial{T}, n) where T
    g.k == 0 && return T[(-1)^(n*abs(F.delta(g, b))) for b in F.masks(g)]
    return T[cispi(n*g.k*F.delta(g, b)/g.n) for b in F.masks(g)]
end

# The two base digits of the mask count ket and bra insertions.
# Adding masks without a carry gives all terms of the truncated product.
function combine!(apply, g, X, Y, n, d)
    p = phases(g, n)
    for ((q, j), y) in Y
        u = q+F.delta(g, j)-d
        for a in 0:(g.base-1-j%g.base), c in 0:(g.base-1-j÷g.base)
            i = a+c*g.base
            haskey(X, (u, i)) || continue
            apply((u, i), (q, j), (q, j+i), p[j+1])
        end
    end
end

function product(g, X, Y, n, d)
    Z = empty(X)
    combine!(g, X, Y, n, d) do i, j, k, f
        x, y = X[i], Y[j]
        haskey(Z, k) || (Z[k] = zeros(eltype(y), size(x, 1), size(y, 2)))
        mul!(Z[k], x, y, f, true)
    end
    return Z
end

zeroslike(X) = Dict(k => zero(x) for (k, x) in X)

function pullprod!(g, X, Y, n, d, dX, dY, dZ)
    combine!(g, X, Y, n, d) do i, j, k, f
        mul!(dX[i], dZ[k], transpose(Y[j]), f, true)
        mul!(dY[j], transpose(X[i]), dZ[k], f, true)
    end
end

function power!(g, S, n)
    haskey(S, n) && return S[n]
    m = iseven(n) ? n÷2 : n-1
    return S[n] = product(g, power!(g, S, m), power!(g, S, n-m), m, 0)
end

function traceval(g, X, Y, n; derivative = nothing)
    p = phases(g, n)
    v = 0.0
    for ((q, j), y) in Y
        key = (q+F.delta(g, j), g.base^2-1-j)
        haskey(X, key) || continue
        x = X[key]
        f = (g.k != 0 && isodd(q) ? -1 : 1)*p[j+1]
        if isnothing(derivative)
            v += real(f*sum(transpose(x).*y))
        else
            dX, dY, scale = derivative
            dX[key] .+= (scale*f).*transpose(y)
            dY[q, j] .+= (scale*f).*transpose(x)
        end
    end
    return v
end

function objective(g, terms)
    W = Dict(d => assemble(g, terms[d], d) for d in -1:2)
    S = Dict(1 => W[2])
    Y = power!(g, S, g.n-2)
    partner(d) = d == 2 ? 2 : -d
    code(d) = d == 2 ? 0 : d
    X = Dict(d => product(g, W[d], W[partner(d)], 1, code(d)) for d in -1:2)
    A = Dict(d => traceval(g, X[d], Y, 2) for d in -1:2)
    z = A[2]
    en = sum(A[d] for d in -1:1)/z

    # Reverse the normalized energy, then the repeated squarings. The
    # derivative of a repeated factor contributes on both sides.
    dY = zeroslike(Y)
    dW = Dict(d => zeroslike(W[d]) for d in -1:2)
    for d in -1:2
        a = partner(d)
        dX = zeroslike(X[d])
        traceval(g, X[d], Y, 2; derivative = (dX, dY, (d == 2 ? -en : 1.0)*g.n/z))
        pullprod!(g, W[d], W[a], 1, code(d), dW[d], dW[a], dX)
    end
    dS = Dict(1 => dW[2], (g.n-2) => dY)
    for n in sort(collect(keys(S)); rev = true)
        n == 1 && continue
        m = iseven(n) ? n÷2 : n-1
        for i in (m, n-m)
            haskey(dS, i) || (dS[i] = zeroslike(S[i]))
        end
        pullprod!(g, S[m], S[n-m], m, 0, dS[m], dS[n-m], dS[n])
    end
    G = zero.(g.matrices)
    for d in -1:2
        pullsite!(G, g, terms[d], dW[d])
    end
    return (en+4.761248)*g.n, G
end

function coordinates(g, entries)
    terms = Dict(d => prepare(g, d) for d in -1:2)
    A = g.matrices
    x = [real(A[a][p])/s for (a, p, s) in entries]
    ids = [j for (j, (a, _, _)) in enumerate(entries) if a > 5 && g.k != 0]
    append!(x, [imag(A[a][p])/s for (a, p, s) in entries[ids]])
    W = ones(length(x))
    for (j, (a, _, _)) in enumerate(entries)
        W[j] = a > 10 ? 30.0 : a > 5 ? 2.0 : 1/g.n
    end
    W[(length(entries)+1):end] = W[ids]
    function loss(v)
        for (j, (a, p, s)) in enumerate(entries)
            A[a][p] = v[j]*s
        end
        for (j, (a, p, s)) in enumerate(entries[ids])
            A[a][p] += im*v[j+length(entries)]*s
        end
        f, d = objective(g, terms)
        z = [real(d[a][p])*s for (a, p, s) in entries]
        append!(z, [-imag(d[a][p])*s for (a, p, s) in entries[ids]])
        return f, z
    end
    return x, W, loss
end

# The charged optimization has many more parameters, so use the
# limited-memory version of BFGS with at most fifty pairs.
function minimize(g, entries, steps)
    x, W, loss = coordinates(g, entries)
    f, df = loss(x)
    scale = 1.0
    history = Tuple{Vector{Float64},Vector{Float64},Float64}[]
    for _ in 1:steps
        p = copy(df)
        z = zeros(length(history))
        for i in reverse(eachindex(history))
            a, b, c = history[i]
            z[i] = dot(p, a)*c
            p -= z[i]*b
        end
        p .*= W .* scale
        for i in eachindex(history)
            a, b, c = history[i]
            p += (z[i]-dot(b, p)*c)*a
        end
        p = -p
        d = dot(p, df)
        a = min(1.0, 0.04/norm(p))
        y = x+a*p
        h, dh = loss(y)
        while !(h <= f+1e-4*a*d) && a > 1e-12
            a *= 0.5
            y = x+a*p
            h, dh = loss(y)
        end
        if a <= 1e-12
            loss(x)
            break
        end
        r, v = y-x, dh-df
        rv = dot(r, v)
        if rv > 1e-19
            length(history) >= 50 && popfirst!(history)
            push!(history, (r, v, 1/rv))
            scale = rv/dot(W.*v, v)
        end
        f, df, x = h, dh, y
    end
    return f
end

function charged(t, n, k, X, rho, steps)
    g, entries, m = initial_charges(t, n, k, X, rho)
    e = minimize(g, entries, steps)
    @printf("Mode %d, trial energy %.10f\n", k, e)
    charge = m .- transpose(m)
    function column(j, f = real)
        return [string(round(Int, 2.0^44*f(g.matrices[i, j][p])))
                for i in 1:5 for p in findall(==(i-4+j), charge)]
    end
    return [string.(m), column(1), column(2), k == 0 ? column(3) : column(2, imag)]
end
