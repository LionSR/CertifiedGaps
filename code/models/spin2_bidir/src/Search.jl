# The k=0 and k=1 matrices have entries quadratic and linear, respectively,
# in the edge operators. Cache their coefficients for repeated line searches.
struct Block
    J::Int
    H::Matrix{Float64}
    linear::Vector{Tuple{Int,Int,Float64}}
    quadratic::Vector{Tuple{Int,Int,Int,Float64}}
end

angular(args...) = Float64(R.factor(args...))*2.0^-100

function block(b, ids)
    (; sp, k, J, index) = b
    n = length(sp)
    H = zeros(b.n, b.n)
    ix = LinearIndices(H)
    lin = Tuple{Int,Int,Float64}[]
    quad = Tuple{Int,Int,Int,Float64}[]
    for ((a, c, u, w), (i, s, h)) in index
        push!(lin, (ix[i, i], a, 1/h), (ix[i, i], c, 1/h))
        if k == 0
            for d in 1:n, e in 1:n
                v, z = ids[a, d], ids[c, e]
                key = (d, e, u, w)
                (iszero(v*z) || !haskey(index, key)) && continue
                j, t, g = index[key]
                f = angular(sp[a], sp[c], u, sp[d], sp[e], 0, 0, 0, 0, 0, h*g)
                iszero(f) && continue
                push!(quad, (ix[i, j], n+abs(v), n+abs(z), s*t*f*sign(v*z)))
            end
        else
            @assert k == 1
            for side in 0:1
                aa, cc = side == 1 ? (c, a) : (a, c)
                for d in 1:n
                    z = ids[aa, d]
                    iszero(z) && continue
                    for v in R.spins(sp[d], sp[cc])
                        abs(v-u) <= 1 || continue
                        key = side == 1 ? (a, d, v, 2) : (d, c, v, 2)
                        haskey(index, key) || continue
                        j, t, g = index[key]
                        f = angular(sp[aa], sp[cc], u, sp[d], v, 2, 2, J, side, k, h*g)
                        iszero(f) || push!(lin, (ix[i, j], n+abs(z), s*t*f*sign(z)))
                    end
                end
            end
        end
    end
    return Block(J, H, lin, quad)
end

function geometry(s)
    ids = layout(s, 1).ids
    return [[block(t, ids) for t in sectors(s, k)] for k in 0:1]
end

function evaluate!(b, x)
    H = fill!(b.H, 0.0)
    for (i, j, v) in b.linear
        H[i] += x[j]*v
    end
    for (i, j, k, v) in b.quadratic
        H[i] += x[j]*x[k]*v
    end
    return H
end

# The derivative of the log trace divided by beta is an expectation.
# Dropping small Boltzmann weights here only affects the trial proposal.
function gradient(blocks, x, beta; cutoff = 28.0)
    y = zeros(length(x))
    z = 0.0
    c = -Inf
    for b in blocks
        H = Symmetric(evaluate!(b, x))
        w, U = isfinite(c-cutoff) ? eigen!(H, c-cutoff/beta, Inf) : eigen!(H)
        isempty(w) && continue
        if last(w) > c
            f = exp((c-last(w))*beta)
            y .*= f
            z *= f
            c = last(w)
        end
        p = (2b.J+1).*exp.((w .- c).*beta)
        z += sum(p)
        rho = (U .* p')*U'
        for (i, j, v) in b.linear
            y[j] += rho[i]*v
        end
        for (i, j, k, v) in b.quadratic
            y[j] += rho[i]*v*x[k]
            y[k] += rho[i]*v*x[j]
        end
    end
    return c+log(z)/beta, y/z
end

function loss(g, x, beta; cutoff = 28.0)
    a, da = gradient(g[1], x, beta; cutoff)
    c, dc = gradient(g[2], x, beta; cutoff)
    return SHIFT+a-c, da-dc
end

# Differentiate the two ends of the k=0 problem independently. They no longer
# have a swap symmetry. The mixed derivative of the log trace gives the metric
# on normalized boundary functions and is insensitive to the energy gauge.
function endblock(sp, ids, J, x)
    n = length(sp)
    states = [(i, j) for i in 1:n for j in 1:n if J in R.spins(sp[i], sp[j])]
    H = zeros(length(states), length(states))
    deriv = Tuple{Int,Int,Int,Int,Float64}[]
    for (u, (i, j)) in enumerate(states)
        H[u, u] = x[i]+x[j]
        for (v, (k, l)) in enumerate(states)
            a, b = ids[i, k], ids[j, l]
            iszero(a*b) && continue
            f = angular(sp[i], sp[j], J, sp[k], sp[l], 0, 0, 0, 0, 0, 1)*sign(a*b)
            iszero(f) && continue
            h, r = n+abs(a), n+abs(b)
            H[u, v] += f*x[h]*x[r]
            push!(deriv, (u, v, h, r, f))
        end
    end
    return (; H, deriv, states)
end

function metric(sp, x, beta)
    np = length(x)
    ids = layout(sp, 1).ids
    z = 0.0
    c = -Inf
    m = zeros(np, np)
    g = zeros(np)
    for J in 0:(2maximum(sp))
        (; H, deriv, states) = endblock(sp, ids, J, x)
        d = length(states)
        iszero(d) && continue
        w, U = eigen!(Symmetric(H); alg = LinearAlgebra.DivideAndConquer())
        if last(w) > c
            f = exp((c-last(w))*beta)
            z *= f
            m .*= f
            g .*= f
            c = last(w)
        end
        p = (2J+1).*exp.((w .- c).*beta)
        z += sum(p)
        last(p) < 1e-16 && continue
        rho = (U .* p')*U'
        for (u, v, a, b, f) in deriv
            m[a, b] += rho[u, v]*f
        end
        A = zeros(d, np)
        B = zeros(d, np)
        for t in d:-1:1
            p[t] < 1e-16 && break
            fill!(A, 0.0)
            fill!(B, 0.0)
            for (u, (i, j)) in enumerate(states)
                A[u, i] += U[u, t]
                B[u, j] += U[u, t]
            end
            for (u, v, a, b, f) in deriv
                A[u, a] += U[v, t]*f*x[b]
                B[u, b] += U[v, t]*f*x[a]
            end
            C = transpose(view(U, :, 1:t))*A
            D = transpose(view(U, :, 1:t))*B
            g .+= p[t]*C[t, :]
            for v in 1:t
                h = w[t]-w[v]
                weight = h == 0 ? beta : -expm1(-beta*h)/h
                D[v, :] .*= (v == t ? 1 : 2)*p[t]*weight
            end
            mul!(m, C', D, 1.0, 1.0)
        end
    end
    return Symmetric((m+m')/(2z)-beta*(g*g')/z^2)
end

function preconditioner(s, x, beta, reg)
    d, V = eigen(metric(s, x, beta))
    return V*Diagonal(0.5 ./ max.(d, reg))*V'
end

"""
Propose a boundary by minimizing the negative log Rayleigh quotient.

BFGS starts from a regularized inverse metric. Every restart recomputes that
metric, since small perturbations can radically change nearly null directions.
"""
function optimize(trial, beta, steps; restart = 40, reg = 1e-8, report = nothing)
    (; s, x) = trial
    length(x) == length(s)+length(layout(s, 1).pairs) || error("invalid parameter count")
    g = geometry(s)
    v, d = loss(g, x, beta)
    H = preconditioner(s, x, beta, reg)
    for i in 1:steps
        r = -H*d
        norm(r) > 0.8 && (r *= 0.8/norm(r))
        alpha = 1.0
        vn, dn = loss(g, x+r, beta)
        while vn > v+1e-4*alpha*dot(d, r) && alpha > 1e-8
            alpha *= 0.5
            vn, dn = loss(g, x+alpha*r, beta)
        end
        vn <= v || break
        a = alpha*r
        y = dn-d
        ay = dot(a, y)
        if ay > 1e-18
            h = H*y
            H += ((1+dot(y, h)/ay)*(a*a')-(h*a'+a*h'))/ay
        end
        x += a
        v, d = vn, dn
        isnothing(report) || report(i, exp(-v*beta), norm(d))
        if i % restart == 0 && i < steps
            H = preconditioner(s, x, beta, reg)
        end
    end
    return (; s, x)
end
