"""Variational proposals starting from the tracked dimension-295 tensor."""
module BulkSearch

using LinearAlgebra, Random
using ..Pilot: ThermalSearch, Bulk
const R = Bulk.R

function geometry(m)
    js = eachindex(m)
    pairs = [(i, j) for i in js for j in js if 2 in R.spins(i-1, j-1)]
    parts = [(i, k, (2r+1)*Float64(R.weight(r)),
              [(j, Float64(R.tensorproduct(i-1, j-1, k-1, 2, 2, r)))
               for j in js if (i, j) in pairs && (j, k) in pairs])
             for r in 0:4 for i in js for k in js if r in R.spins(i-1, k-1)]
    dims = 2collect(js) .- 1
    ranges = [(e-a+1):e for (a, e) in zip(m, cumsum(m))]
    slots = [(a, b, R.parity(i+j)) for (i, j) in pairs if i <= j
             for a in ranges[i] for b in ranges[j] if a <= b]
    return (; m, pairs, dims, parts, slots, ranges)
end

blocks(A, g) = [view(A, r, t) for r in g.ranges, t in g.ranges]
inner(x, y, g) = sum(n*dot(x[i], y[i]) for (i, n) in enumerate(g.dims))
unit(x, g) = x ./ sqrt(inner(x, x, g))

function transfer!(y, A, x, g, tmp)
    foreach(z -> fill!(z, 0.0), y)
    for (i, j) in g.pairs
        a = A[i, j]
        w = view(tmp, axes(a)...)
        mul!(w, a, x[j])
        mul!(y[i], w, a', 5.0/g.dims[i], 1.0)
    end
    return y
end

# Conjugate gradients for lambda - T with a rank-one shift along the leading
# vector. A small residual is useful for proposing dyadics only.
function solve(A, g, tmp, X, lambda, b)
    r, z, v, a = copy.(b), zero.(b), copy.(b), zero.(b)
    rr = inner(r, r, g)
    for _ in 1:70
        rr < 1e-28 && break
        transfer!(a, A, v, g, tmp)
        alpha = inner(v, X, g)
        for i in eachindex(a)
            @. a[i] = lambda*v[i]+alpha*X[i]-a[i]
        end
        t = rr/inner(v, a, g)
        for i in eachindex(r)
            @. r[i] -= t*a[i]
            @. z[i] += t*v[i]
        end
        h = inner(r, r, g)
        beta = h/rr
        for i in eachindex(v)
            @. v[i] = r[i]+beta*v[i]
        end
        rr = h
    end
    return z
end

function eigenmode(A, g, tmp, x)
    y = zero.(x)
    for _ in 1:6
        transfer!(y, A, x, g, tmp)
        z = inner(x, y, g)
        for j in eachindex(x)
            @. y[j] -= z*x[j]
        end
        inner(y, y, g) < 1e-27 && return x, z
        x = unit(x .+ solve(A, g, tmp, x, z, y), g)
    end
    return x, inner(x, transfer!(y, A, x, g, tmp), g)
end

# Differentiate <x,Bx>/z², including the response of the normalized
# transfer eigenvector x. B inserts the shifted physical bond.
function loss(a, g, x0)
    A = blocks(a, g)
    tmp = zeros(maximum(g.m), maximum(g.m))
    x, z = eigenmode(A, g, tmp, x0)
    y, da = zero.(x), zero(a)
    d = blocks(da, g)
    for (i, k, f, parts) in g.parts
        b = zeros(g.m[i], g.m[k])
        for (j, h) in parts
            mul!(b, A[i, j], A[j, k], h, 1.0)
        end
        t = b*x[k]
        mul!(y[i], t, b', f/g.dims[i], 1.0)
        db = x[i]*t
        for (j, h) in parts
            mul!(d[i, j], db, A[j, k]', 2h*f, 1.0)
            mul!(d[j, k], A[i, j]', db, 2h*f, 1.0)
        end
    end
    e = inner(y, x, g)
    h = solve(A, g, tmp, x, z, [v-e*u for (u, v) in zip(x, y)])
    for (i, j) in g.pairs
        d[i, j] .+= 20*(h[i]-(e/z)*x[i])*A[i, j]*x[j]
    end
    return e/z^2, da ./ z^2, x, z
end

function balanced(g, a, x)
    v = copy(a)
    A, V = blocks(a, g), blocks(v, g)
    modes = [eigen(Symmetric(h)) for h in x]
    for (i, j) in g.pairs
        V[i, j] .= modes[i].vectors'*A[i, j]*modes[j].vectors
    end
    return v, [diagm(u.values) for u in modes]
end

# L-BFGS in coordinates weighted by the two endpoint densities.
function direction(history, d)
    p = copy(d)
    isempty(history) && return 0.01p
    coef = zeros(length(history))
    for j in reverse(eachindex(history))
        y, h, b = history[j]
        coef[j] = b*dot(y, p)
        axpy!(-coef[j], h, p)
    end
    _, h, b = last(history)
    p .*= 1/(b*dot(h, h))
    for j in eachindex(history)
        y, h, b = history[j]
        axpy!(coef[j]-b*dot(p, h), y, p)
    end
    return p
end

function evaluate(v, weights, g, x)
    a = zeros(sum(g.m), sum(g.m))
    for (j, (r, c, p)) in enumerate(g.slots)
        a[r, c] = v[j]*weights[j]
        a[c, r] = p*a[r, c]
    end
    e, d, t, _ = loss(a, g, x)
    dv = [weights[j]*(r == c ? d[r, c] : d[r, c]+p*d[c, r])
          for (j, (r, c, p)) in enumerate(g.slots)]
    return e, dv, t, a
end

function optimize(g, a, x; steps = 300)
    # Restart periodically in a new basis to keep the metric diagonal.
    for i in 1:50:steps
        _, _, h, z = loss(a, g, x)
        a, x = balanced(g, a/sqrt(z), h)
        X = reduce(vcat, diag.(x))
        weights = [1/sqrt(max(1e-20, X[r]*X[c])*(r == c ? 1 : 2))
                   for (r, c, _) in g.slots]
        v = [a[r, c]/weights[j] for (j, (r, c, _)) in enumerate(g.slots)]
        f, d, x, a = evaluate(v, weights, g, x)
        history = Tuple{Vector{Float64},Vector{Float64},Float64}[]
        for _ in i:min(steps, i+49)
            p = direction(history, d)
            alpha = min(1.0, 0.15/norm(p .* weights))
            w = v-alpha*p
            e, de, t, u = evaluate(w, weights, g, x)
            while !(e <= f-1e-4*alpha*dot(p, d)) && alpha > 1e-11
                alpha *= 0.5
                w = v-alpha*p
                e, de, t, u = evaluate(w, weights, g, x)
            end
            alpha <= 1e-11 && break
            y, h = w-v, de-d
            b = dot(y, h)
            if b > 1e-22
                length(history) >= 32 && popfirst!(history)
                push!(history, (y, h, 1/b))
            end
            f, d, x, a, v = e, de, t, u, w
        end
    end
    f, _, x, z = loss(a, g, x)
    println("Dimension ", dot(g.m, g.dims), ", shifted trial energy per site ", f)
    flush(stdout)
    return g, balanced(g, a/sqrt(z), x)...
end

function extend(g, a, x, m)
    h = geometry(m)
    rng = Xoshiro(292)
    b = zeros(sum(m), sum(m))
    scales = reduce(vcat, [[diag(x[i]); fill(x[i][1, 1]/2, m[i]-g.m[i])] for i in eachindex(x)])
    for (i, j, p) in h.slots
        b[i, j] = 0.005*randn(rng)*sqrt(min(scales[i]/scales[j], scales[j]/scales[i]))
        b[j, i] = p*b[i, j]
    end
    idx = reduce(vcat, [h.ranges[i][1:g.m[i]] for i in eachindex(x)])
    b[idx, idx] = a
    return h, b, unit([diagm(scales[r]) for r in h.ranges], h)
end

"""Grow and optimize a trial, then convert to the primitive integer basis."""
function proposal()
    m = [6, 10, 12, 10, 8, 4, 1]
    s, a, rho = ThermalSearch.initial(m)
    g = geometry(m)
    a = (a+a' .* R.parity.(s .+ s'))/2
    x = unit([diagm(sqrt.(rho[r])) for r in g.ranges], g)
    g, a, x = optimize(g, a, x; steps = 200)
    for size in ([8, 17, 18, 15, 9, 4, 1], [9, 23, 25, 20, 11, 5, 1],
                 [10, 31, 34, 25, 15, 7, 2])
        g, a, x = optimize(extend(g, a, x, size)...)
    end
    scale = Float64(Bulk.SCALE)
    X = [string.(max.(1, round.(Int, diag(h) .* scale))) for h in x]
    Z = map(Bulk.blocks(length(m)-1)) do (i, j)
        _, n = R.raw(i, j, 2)
        b = a[g.ranges[i+1], g.ranges[j+1]]
        z = round.(Int, b .* (scale/sqrt(Float64(n))))
        string.(vec(i == j ? Matrix(Symmetric(z)) : z))
    end
    return Any[X, Z]
end

end
