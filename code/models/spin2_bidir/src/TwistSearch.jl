"""Propose rank-one virtual insertions in a fixed site tensor on a ring with a half turn."""
module TwistSearch

using LinearAlgebra
using ..Pilot: BulkSearch, ThermalSearch, PaperVTrials, SHIFT
const P = PaperVTrials
const R = ThermalSearch.R
const SHIFT64 = Float64(SHIFT)
const MULT = [4, 6, 7, 6, 3, 1]
const PAIRS = ((160, 1), (160, 3), (256, 1), (256, 3))
const MIDPAIRS = ((54, 1), (54, 53), (80, 1), (80, 79))

function site(m)
    s, a, rho = ThermalSearch.initial(m)
    g = BulkSearch.geometry(m)
    a = (a+a' .* R.parity.(s .+ s'))/2
    x = BulkSearch.unit([diagm(sqrt.(rho[r])) for r in g.ranges], g)
    _, a, _ = BulkSearch.optimize(g, a, x; steps = 200)
    a = (a+a' .* R.parity.(s .+ s'))/2
    row = Int[]
    for i in eachindex(m), j in eachindex(m)
        2 in R.spins(i-1, j-1) || continue
        append!(row, vec(round.(Int, a[g.ranges[i], g.ranges[j]]' .* 2.0^47)))
    end
    return row
end

floats(b) = b.x .* 2.0^b.e
const Term = Tuple{Int,Int,Int,Float64}

# Like P.basic, but expose a linear map on link coordinates to obtain the
# full quadratic form without repeated evaluation on polarization pairs.
function basis(m, q, p, t)
    x, _ = P.regions(m, q)
    y, _ = P.regions(m, p)
    z, _ = P.regions(m, 1)
    terms = Term[]
    for ((i, k), rows) in x, j in 0:(length(m)-1)
        to = t == :U ? (j, k) : (i, j)
        link = t == :U ? (i, j) : (k, j)
        haskey(y, to) && haskey(z, link) || continue
        c = Float64(P.coupling(q, p, t, i, j, k))*2.0^-62
        for r in 1:m[i+1], h in 1:m[k+1], v in 1:m[j+1]
            a = rows[(r-1)*m[k+1]+h]
            b = y[to][t == :U ? (v-1)*m[k+1]+h : (r-1)*m[j+1]+v]
            d = z[link][((t == :U ? r : h)-1)*m[j+1]+v]
            push!(terms, (a, b, d, c))
        end
    end
    return terms
end

function geometry(m, a)
    N = last(P.regions(m, 1))
    X = P.unpack(m, a, 2)
    K = P.clusters(m, X, 1)
    qs = 0:min(6, 2length(m)-2)
    E = Dict(q => floats(P.channel(m, q, K[0, 0], 0)) for q in qs)
    H = Dict(q => floats(P.channel(m, q, K[1, 1], 1))+(SHIFT64-4.75)*E[q]^2 for q in qs)
    V = Dict(q => eigen(Symmetric(E[q])) for q in qs)
    h = Dict(q => V[q].vectors'*H[q]*V[q].vectors for q in qs)
    nbr = Dict(q => [p for p in qs if P.adj(q, p)] for q in qs)
    O = Dict{Tuple{Int,Int},Matrix{Float64}}()
    U = Dict{Tuple{Int,Int},Vector{Term}}()
    W = empty(U)
    for q in qs, p in nbr[q]
        G = floats(P.basic(m, X, q, p, :G))
        O[q, p] = G*E[p]-E[q]*G
        U[q, p] = basis(m, q, p, :U)
        W[q, p] = basis(m, q, p, :V)
    end
    return (; N, qs, nbr, E, V, h, O, U, W)
end

# Fix the leading eigenvector on either side of the insertion pair.
function act(g, q, p, t, v, rev)
    Y = zeros(length(g.V[p].values), g.N)
    A = t == :U ? g.U : g.W
    if (t == :U) ⊻ rev
        for (i, j, r, c) in A[q, p]
            Y[j, r] += v[i]*c
        end
    else
        for (i, j, r, c) in A[p, q]
            Y[i, r] += v[j]*c
        end
    end
    return Y
end

weight(q, p, rev = false) = Float64(rev ? P.weight(p, q) : P.weight(q, p))

function crossing(g, q, p, v, a, rev, C)
    J = SHIFT64*a*(g.E[p]*C)
    for r in g.nbr[q], s in g.nbr[p]
        P.adj(r, s) || continue
        f = Float64(rev ? P.angular_weight(p, s, r, q, false) : P.angular_weight(q, r, s, p, false))
        iszero(f) && continue
        w = rev ? g.O[r, q]*v : g.O[q, r]'*v
        u = act(g, r, s, :U, w, rev)
        J += f*(rev ? g.O[p, s] : g.O[s, p]')*u
    end
    return J
end

function coincident(g, q, v, a)
    Z = zeros(g.N, g.N)
    for p in g.nbr[q]
        C = weight(q, p)*act(g, q, p, :U, v, false)
        Z += C'*act(g, q, p, :V, v, false)
    end
    J = SHIFT64*a^2*Z
    for r in g.nbr[q], s in g.nbr[r], t in g.nbr[s]
        P.adj(t, q) || continue
        f = Float64(P.angular_weight(q, r, s, t, true))
        iszero(f) && continue
        U = act(g, r, s, :U, g.O[q, r]'*v, false)
        V = act(g, t, s, :V, g.O[t, q]*v, false)
        J += f*(U'*V)
    end
    return Z, J
end

# The norm and the crossing bond are finite Fourier sums. For all other
# bonds we need the first derivative of a power in the bond direction.
function coefficients(n, k, x, y)
    z = j = p = q = dp = dq = 0.0
    for l in 1:(n-1)
        r = n-l-1
        a = R.parity(l)*cospi(k*l/n)
        b = R.parity(l+1)*cospi(k*(l+1)/n)
        c = x^r*y^(l-1)
        z += a*c*x*y
        j += 2a*c
        p += b*c*y
        q += a*c*y
        dp += b*c*l
        r > 0 && (dq += a*x^(r-1)*y^l*r)
    end
    return z, j, q, dq, p, dp
end

function accumulate!(Z, H, g, a, q, v, w, h, p, rev, tau, labels)
    B = g.V[p].vectors
    b = g.V[p].values
    C = weight(q, p, rev)*act(g, q, p, :U, v, rev)
    J = B'*crossing(g, q, p, v, a, rev, C)
    U = B'*C
    V = B'*act(g, q, p, :V, v, rev)
    Uw = B'*(weight(q, p, rev)*act(g, q, p, :U, w, rev))
    Vw = B'*act(g, q, p, :V, w, rev)
    for (row, (n, k)) in enumerate(labels)
        A = zeros(length(b), 6)
        for i in eachindex(b)
            rev && abs(b[i]) > tau && continue
            if rev
                z, j, r, dr, s, ds = coefficients(n, k, b[i], a)
                A[i, :] .= (z, j, s, ds, r, dr)
            else
                A[i, :] .= coefficients(n, k, a, b[i])
            end
        end
        z, j, r, dr, s, ds = eachcol(A)
        # In the other sector the derivative acts by divided differences.
        D = (s .- s') ./ (b .- b')
        for i in eachindex(D)
            isfinite(D[i]) || (D[i] = 0.0)
        end
        D[diagind(D)] .= ds
        Z[row] += U'*(z .* V)
        H[row] += J'*(j .* V)+Uw'*(r .* V)+U'*(r .* Vw+h .* dr .* V+(D .* g.h[p])*V)
    end
end

function solution(Z, H)
    val, W = eigen(Symmetric((Z+Z')/2))
    ids = findall(>(maximum(val)*1e-12), val)
    U = W[:, ids]*Diagonal(inv.(sqrt.(val[ids])))
    V = U'*H*U
    e, R = eigen(Symmetric((V+V')/2))
    println("Estimated shifted energy ", first(e))
    x = U*R[:, 1]
    return string.(round.(Int, x .* (2.0^47/maximum(abs, x))))
end

function forms(g, labels, tau)
    Z = [zeros(g.N, g.N) for _ in labels]
    H = deepcopy(Z)
    # Pairs with one slow mode give a good search direction on these
    # lengths. Neither this truncation nor the cutoff in q enters the check.
    for q in g.qs
        B = g.V[q].vectors
        vals = g.V[q].values
        for i in eachindex(vals)
            a = vals[i]
            abs(a) > tau || continue
            v = B[:, i]
            h = g.h[q][i, i]
            u = g.h[q][:, i] ./ (a .- vals)
            u[i] = 0.0
            w = B*u
            C, J = coincident(g, q, v, a)
            for (row, (n, _)) in enumerate(labels)
                Z[row] += a^n*C
                H[row] += a^(n-2)*J
            end
            for p in g.nbr[q], rev in (false, true)
                accumulate!(Z, H, g, a, q, v, w, h, p, rev, tau, labels)
            end
        end
    end
    return Z, H
end

"""Round an optimized site and four virtual links to the verifier's dyadic grid."""
function proposal(labels = PAIRS; tau = 0.845)
    a = site(MULT)
    Z, H = forms(geometry(MULT, a), labels, tau)
    return Any[string.(a), (solution(z, h) for (z, h) in zip(Z, H))...]
end

end
