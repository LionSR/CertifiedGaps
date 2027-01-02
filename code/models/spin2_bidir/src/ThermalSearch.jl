"""
Floating-point proposals for the projected thermal step. Derivatives and
truncations affect the search only. The integer and interval verifiers
use the rounded proposal and do not call the optimizer.
"""
module ThermalSearch

using LinearAlgebra, JSON3, Printf
using ..Pilot: Spatial, FiniteSpectra

const H = Spatial.HalfChain
const R = Spatial.R
const Tr = H.Trials
const F = FiniteSpectra

# Balance the two fixed points of the virtual transfer before truncation.
# The factors sqrt(5) convert from the full Frobenius normalization of
# Trials to unit weight for each magnetic component.
function initial(m)
    file = joinpath(H.SPIN2, "results", "trial-295-symmetric-certificate.json")
    data = JSON3.read(read(file, String))
    s = collect(Int, data.virtual_spins)
    t = Tr.templates(s)
    x = Tr.canonicalize(t, parse.(Float64, data.integer_parameters).*t.norms)
    ev = eigen(Tr.singlet_transfer(t, x)')
    r = argmax(real.(ev.values))
    y = real.(ev.vectors[:, r])
    y /= sum(z for ((i, j), z) in zip(t.singlets, y) if i == j)
    x /= sqrt(5real(ev.values[r]))
    L = zeros(length(s), length(s))
    for ((i, j), z) in zip(t.singlets, y)
        L[i, j] = z/(2s[i]+1)
    end
    X = zero(L)
    for ((i, j), z) in zip(t.pairs, x)
        X[i, j] = z
    end
    d, U = H.diagonalize(s, -L)
    idx = Int[]
    for (j, count) in enumerate(m)
        a = sort(findall(==(j-1), s); by = i -> d[i])
        append!(idx, a[1:count])
    end
    rho = -d[idx]
    V = U[:, idx]
    D = Diagonal(rho.^0.25)
    return s[idx], D*(V'*X*V)/D, rho
end

# Each entry of a channel is a sum of products of two reduced tensor
# entries. Keep the angular factors and linear indices for all iterations.
const Term = Tuple{Int,Int,Int,Float64}

function channels(s, q)
    inds = [(i, k) for i in eachindex(s) for k in eachindex(s) if q in R.spins(s[i], s[k])]
    d = length(inds)
    li = LinearIndices((d, d))
    ci = LinearIndices((length(s), length(s), 5))
    M, B = Term[], Term[]
    for (a, (i, k)) in enumerate(inds), (b, (j, l)) in enumerate(inds)
        for t in intersect(R.spins(s[i], s[j]), R.spins(s[k], s[l]), 0:4)
            f = Float64(R.channel(s[i], s[k], s[j], s[l], t, q))
            iszero(f) && continue
            t == 2 && push!(M, (li[a, b], ci[i, j, 1], ci[k, l, 1], f))
            push!(B, (li[a, b], ci[i, j, t+1], ci[k, l, t+1], f*Float64(R.weight(t))))
        end
    end
    return (; q, d, M, B)
end

function coupling(s)
    terms = Term[]
    ci = LinearIndices((length(s), length(s), 5))
    for i in eachindex(s), j in eachindex(s), k in eachindex(s)
        2 in R.spins(s[i], s[j]) && 2 in R.spins(s[j], s[k]) || continue
        for r in intersect(0:4, R.spins(s[i], s[k]))
            f = Float64(R.tensorproduct(s[i], s[j], s[k], 2, 2, r))
            iszero(f) || push!(terms, (ci[i, k, r+1], ci[i, j, 1], ci[j, k, 1], f))
        end
    end
    return terms
end

function contract(terms, X, A)
    for (k, i, j, f) in terms
        A[k] += X[i]*X[j]*f
    end
    return A
end

function deriv!(dx, terms, X, da, weight)
    for (k, i, j, f) in terms
        v = da[k]*f*weight
        dx[i] += X[j]*v
        dx[j] += X[i]*v
    end
end

# In the trace derivative the sum over insertion positions is precisely
# the first derivative of the transfer power in the bond direction.
function power_derivative(M, B, n)
    n == 1 && return M, B
    A, C = power_derivative(M, B, n÷2)
    D = A*A
    H = mul!(A*C, C, A, 1.0, 1.0)
    iseven(n) && return D, H
    return D*M, mul!(D*B, H, M, 1.0, 1.0)
end

function energy(g, X, n)
    Y = contract(g.c, X, zeros(size(X)..., 5))
    dz, df, dy = zero(X), zero(X), zero(Y)
    z = f = 0.0
    for T in g.tabs
        M = contract(T.M, X, zeros(T.d, T.d))
        B = contract(T.B, Y, zeros(T.d, T.d))
        A, C = power_derivative(M, B, n-2)
        D = A*M
        p = 2T.q+1
        z += p*dot(D', M)
        f += p*dot(A', B)
        deriv!(dz, T.M, X, D', p*n)
        deriv!(df, T.M, X, C', p)
        deriv!(dy, T.B, Y, A', p)
    end
    deriv!(df, g.c, X, dy, 1.0)
    v = f/z
    return n*v, vec((n/z)*(df-v*dz))
end

function optimize(s, A, rho, n, steps, cutoff)
    tabs = [channels(s, q) for q in 0:min(cutoff, 2maximum(s))]
    g = (; tabs, c = coupling(s))
    x = vec(A)
    W = vec(1 ./ (0.00001 .+ 15sqrt.(rho*rho')))
    H = diagm(W/n)
    loss(z) = energy(g, reshape(z, size(A)), n)
    f, df = loss(x)
    for j in 1:steps
        p = -H*df
        norm(p) > 0.5 && (p *= 0.5/norm(p))
        a = 1.0
        y = x+a*p
        h, dh = loss(y)
        while !(h <= f+1e-4*a*dot(df, p)) && a > 1e-8
            a *= 0.5
            y = x+a*p
            h, dh = loss(y)
        end
        a <= 1e-8 && break
        u, v = dh-df, a*p
        d = dot(u, v)
        if d > 1e-19
            w = H*u
            H += ((1+dot(u, w)/d)*v*v'-v*w'-w*v')/d
        end
        f, df, x = h, dh, y
    end
    @printf("Dimension %d, trial energy %.10f\n", sum(2s .+ 1), f)
    block = first(tabs)
    r = maximum(real, eigvals(contract(block.M, x, zeros(block.d, block.d))))
    return reshape(x/sqrt(r), size(A))
end

include("ChargedSearch.jl")

"""Propose the reflection-symmetric site for the 54-site singlet."""
function medium(steps = 90)
    m = [3, 5, 6, 5, 3, 1]
    s, A, rho = initial(m)
    reflect(X) = (X+X' .* R.parity.(s .+ s'))/2
    X = reflect(optimize(s, reflect(A), rho, 54, steps, 4))
    z = [string(round(Int, X[i, j]*2.0^47)) for i in eachindex(s)
         for j in eachindex(s) if 2 in R.spins(s[i], s[j])]
    return Any["54", "6", string.(m), z]
end

"""Propose the four dyadic tensors for a short thermal step."""
function proposal(n = 16; steps = 80, charged_steps = 15)
    @assert n in (16, 24, 36) && steps >= 0 && charged_steps >= 0
    m = [2, 4, 5, 4, 2, 1]
    s, A, rho = initial(m)
    X = optimize(s, A, rho, n, steps, 5)
    z = [string(round(Int, X[i, j]*2.0^47)) for i in eachindex(s)
         for j in eachindex(s) if 2 in R.spins(s[i], s[j])]
    t, V, density = initial([1, 2, 2, 1])
    U = optimize(t, V, density, n, 40, 6)
    trials = [charged(t, n, k, U, density, charged_steps) for k in (0, n+1, 1)]
    return Any[string(n), "2", string.(m), z, trials...]
end

end
