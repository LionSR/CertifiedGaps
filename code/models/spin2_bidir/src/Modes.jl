# A reduced spherical tensor inserted on the left end is linear in its
# independent entries. Reflection gives the corresponding right insertion.
struct Sector
    table::R.Table
    values::Vector{Float64}
    vectors::Matrix{Float64}
end

function eigenspaces(boundary, k)
    (; s, t, q) = boundary
    tabs = Sector[]
    for T in sectors(s, k)
        H = R.matrix(T, T, t; q)
        w, U = eigen!(Symmetric(Matrix(H)); alg = LinearAlgebra.DivideAndConquer())
        push!(tabs, Sector(T, w, U))
    end
    return tabs
end

function insertion(T, W, l, ids)
    paths = Tuple{Int,Int,Int,Float64}[]
    sp = T.sp
    for ((a, b, u, w), (i, s, h)) in T.index
        for c in eachindex(sp)
            z = ids[a, c]
            iszero(z) && continue
            for v in R.spins(sp[c], sp[b])
                key = (c, b, v, w)
                abs(v-u) <= l && haskey(W.index, key) || continue
                j, t, g = W.index[key]
                f = angular(sp[a], sp[b], u, sp[c], v, w, W.J, T.J, 0, -l, h*g)
                iszero(f) || push!(paths, (i, j, abs(z), f*sign(z)*s*t))
            end
        end
    end
    return paths
end

# Keep just one orientation of each pair of distinct energies. For a half turn,
# the magnetic trace and the cosine integral both change sign on reversal.
function integral(a, z, beta, c, periodic, anti, mode)
    d = a-z
    p = exp(beta*(a-c))*(iszero(d) ? 1 : 2)
    if mode == 1
        return periodic*p*(iszero(d) ? beta : -expm1(-beta*d)/d)
    end
    omega = (2mode-3)*pi/beta
    return anti*p*(1+exp(-beta*d))*d/(d^2+omega^2)
end

function forms(tabs, beta, l; cutoff = 33.0)
    s = first(tabs).table.sp
    (; ids, pairs) = layout(s, l)
    np = length(pairs)
    m = zeros(np, np, l == 1 ? 3 : 1)
    c = maximum(last(t.values) for t in tabs)
    for t in tabs
        beta*(c-last(t.values)) > cutoff && continue
        T = t.table
        for u in tabs
            W = u.table
            l in R.spins(T.J, W.J) || continue
            paths = insertion(T, W, l, ids)
            isempty(paths) && continue
            A = zeros(W.n, np)
            eta = R.parity(l)*T.p*W.p
            nu = eta*R.parity(T.J)*(min(T.J, W.J)+1)/((2T.J+1)*(2W.J+1))
            for i in T.n:-1:1
                a = t.values[i]
                beta*(c-a) > cutoff && break
                nv = searchsortedlast(u.values, a)
                iszero(nv) && continue
                fill!(A, 0.0)
                for (p, q, h, f) in paths
                    A[q, h] += f*t.vectors[p, i]
                end
                B = transpose(view(u.vectors, :, 1:nv))*A
                C = similar(B)
                for mode in 1:(l == 1 && T.J != W.J ? 3 : 1)
                    for j in 1:nv
                        w = integral(a, u.values[j], beta, c, eta, nu, mode)
                        for col in 1:np
                            C[j, col] = w*B[j, col]
                        end
                    end
                    mul!(view(m, :, :, mode), B', C, 1.0, 1.0)
                end
            end
        end
    end
    return (; m, c)
end

function extremes(A, B, mode, beta, tol)
    M = Symmetric(A.m[:, :, mode])
    N = Symmetric(B.m[:, :, mode])
    w, V = eigen(M)
    maximum(w) > 0 || error("empty variational subspace")
    idx = findall(>(maximum(w)*tol), w)
    U = V[:, idx]*Diagonal(1 ./ sqrt.(w[idx]))
    values, vectors = eigen(Symmetric(U'*N*U))
    f = exp(beta*(B.c-A.c-SHIFT))
    result(i) = (; value = f*values[i], x = U*vectors[:, i])
    return (; low = result(1), high = result(length(values)))
end

"""
Estimate signed Rayleigh extrema for periodic and twisted insertions.

The modes are the static rank-one and rank-two operators and rank-one
operators at the first two positive frequencies with a temporal half turn.
Discard the nearly null directions of each trial Gram matrix.
"""
function modes(trial, beta; tol = 1e-7)
    b = dyadic(trial)
    a = eigenspaces(b, 0)
    d = eigenspaces(b, 1)
    A = forms(a, beta, 1)
    B = forms(d, beta, 1)
    triplet, first, third = (extremes(A, B, i, beta, tol) for i in 1:3)
    quintet = extremes(forms(a, beta, 2), forms(d, beta, 2), 1, beta, tol)
    return (; triplet, first, third, quintet)
end

# Optimize the margin at a given threshold. The ordinary generalized eigenvector
# can have a tiny norm in the history space, amplifying verification errors.
function slack(A, B, mode, beta, target)
    M = Symmetric(A.m[:, :, mode])
    N = Symmetric(B.m[:, :, mode])
    f = exp(beta*(B.c-A.c-SHIFT))
    loss(z) = Symmetric(sign(target)*f*N-z*M)
    threshold = abs(target)
    d, V = eigen(loss(threshold))
    if last(d) < 1e-7
        # A failed target should still produce a meaningful diagnostic.
        r = extremes(A, B, mode, beta, 1e-6)
        best = target > 0 ? r.high.value : -r.low.value
        d, V = eigen(loss(min(best-0.001, threshold-0.0001)))
    end
    x = V[:, end]
    return (; x, value = f*dot(x, N*x)/dot(x, M*x), margin = last(d))
end

"""Propose unit-norm dyadic insertion coefficients against the Paper V thresholds."""
function proposals(trial, beta)
    targets = parse.(Float64, split(R.limits[beta]))[4:6]
    b = dyadic(trial)
    a = eigenspaces(b, 0)
    d = eigenspaces(b, 1)
    A = forms(a, beta, 1)
    B = forms(d, beta, 1)
    p = slack(A, B, 2, beta, -targets[2])
    q = slack(A, B, 2, beta, targets[3])
    t = slack(forms(a, beta, 2), forms(d, beta, 2), 1, beta, targets[1])
    return (t, p, q)
end
