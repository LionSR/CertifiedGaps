# Enclose the inserted heat traces without matching individual eigenvectors.
# Work with reduced matrices throughout and bound perturbations of each
# time integral in Frobenius norm. This also handles degenerate spectra.
struct CheckedSector
    T::R.Table
    w::Vector{Float64}
    V::Matrix{Float64}
    eta::Float64
    delta::Float64
end

function checked_sectors(b, k)
    tabs = CheckedSector[]
    for T in sectors(b.s, k)
        H = R.matrix(T, T, b.t; q = b.q)
        w, V, cut = select(H, nothing)
        z = enclose(H, V, w, cut)
        eta = sup(to_interval(z.eta))
        delta = sup(to_interval(z.error+ANGULAR_ERROR))
        push!(tabs, CheckedSector(T, w, V, eta, delta))
    end
    return tabs
end

# Each entry has at most two orientations of each coupled state, hence
# at most four contributions rounded to 2^(-46).
const INSERT_ERROR = 2.0^-44

function pair_error(t, u, A, beta, c)
    n, m = size(A)
    g = interval(sup(to_interval(_gamma(max(n, m)+8))))
    a = interval(sup(to_interval(_fnorm(A.nzval))))
    h, k = interval(t.eta), interval(u.eta)
    tiny = interval(2.0^-900)
    # First product A*V, then V'*(A*V). The second factor has norm at
    # most 1+eta, without a dimension factor in the spectral norm.
    first = g*a*sqrt(interval(m))*(1+k)+tiny
    second = g*sqrt(interval(n))*(1+h)*(a*(1+k)+first)+tiny
    rounding = sqrt(interval(n*m))*INSERT_ERROR
    e = second+(1+h)*first+(h+k+h*k)*a+rounding
    w = a+rounding
    d = interval(max(t.delta, u.delta))
    f = exp(beta*(interval(max(maximum(t.w), maximum(u.w)))-interval(c)))
    return sup(beta*f*(e*(2w+e)+beta*d*exp(beta*d)*w^2))
end

function kubo(K, t, u, beta, c, twist)
    @assert all(isfinite, K)
    f = (interval(Float64, pi)/beta)^2
    P = [exp(beta*(interval(a)-interval(c))) for a in t.w]
    Q = [exp(beta*(interval(a)-interval(c))) for a in u.w]
    # Bound integrals with two small Boltzmann factors together. The
    # geometric interpolation is no larger than their maximum.
    cutoff = 2.0^-64
    r = sup(beta*interval(cutoff)*to_interval(_fnorm(K)^2))
    z = interval(-r, r)
    for j in eachindex(u.w), i in eachindex(t.w)
        sup(P[i]) <= cutoff && sup(Q[j]) <= cutoff && continue
        d = interval(t.w[i])-interval(u.w[j])
        g = if twist
            d*(P[i]+Q[j])/(d^2+f)
        elseif abs(t.w[i]-u.w[j]) < 1e-6
            # This branch is valid for any difference of eigenvalues.
            beta*interval(min(inf(P[i]), inf(Q[j])), max(sup(P[i]), sup(Q[j])))
        else
            (P[i]-Q[j])/d
        end
        z += g*interval(K[i, j])^2
    end
    return z
end

function inserted(tabs, x, beta, l, twist)
    c = maximum(maximum(t.w) for t in tabs)
    z = interval(0.0)
    for t in tabs, u in tabs
        T, W = t.T, u.T
        l in R.spins(T.J, W.J) || continue
        twist && T.J == W.J && continue
        A = R.matrix(T, W, x; l)
        e = pair_error(t, u, A, beta, c)
        K = t.V'*(A*u.V)
        a = kubo(K, t, u, beta, c, twist)+interval(-e, e)
        if twist
            q = R.parity(T.J)*(min(T.J, W.J)+1)//((2T.J+1)*(2W.J+1))
            a *= to_interval(q)
        end
        z += R.parity(l)*T.p*W.p*a
    end
    return (; z, c)
end

"""
Enclose reduced insertion quotients in the dyadic auxiliary problem.

The three probes are a static rank-two tensor and two rank-one tensors at
frequency pi/beta. The two latter quotients have opposite target signs.
"""
function bounded_modes(s::Vector{Int}, q::Vector{Int}, T::Vector{Int}, beta::Int,
                       probes::NTuple{3,Vector{Int}})
    @assert 1 <= beta <= 48 && 1 <= length(s) == length(q) <= 64
    @assert all(j -> 0 <= j <= 8, s) && sum(2s .+ 1) <= 210
    @assert all(y -> -(128<<42) < y < (128<<42), q)
    b = (; s, q, t = R.tensors(s, 1, T))
    a = checked_sectors(b, 0)
    d = checked_sectors(b, 1)
    function evaluate(i)
        l = i == 1 ? 2 : 1
        x = R.tensors(s, l, probes[i])
        y = inserted(a, x, beta, l, i != 1)
        w = inserted(d, x, beta, l, i != 1)
        inf(y.z) > 0 || error("insertion norm unresolved")
        shift = interval(w.c)-interval(y.c)-to_interval(EXACT_SHIFT)
        return exp(beta*shift)*w.z/y.z
    end
    return (; quintet = evaluate(1), negative = evaluate(2), positive = evaluate(3))
end
