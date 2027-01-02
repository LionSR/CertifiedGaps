# In a nonorthogonal basis all square roots can be moved to the outer
# metric. Multiply the letters themselves and apply h in the product basis.
function explicit_bonds(t)
    B = Pilot.Bulk
    r = length(t[1])-1
    states = [(i, u, a) for i in 0:r for u in eachindex(t[1][i+1]) for a in (-i):i]
    d = length(states)
    x = [parse(BigInt, t[1][i+1][u]) for (i, u, _) in states]
    g = [binomial(big(2i), i+a) for (i, _, a) in states]
    A = Dict(s => zeros(B.Q, d, d) for s in -2:2)
    for ((i, j), row) in zip(B.blocks(r), t[2])
        p = first(B.R.raw(i, j, 2))
        for (u, (k, h, a)) in enumerate(states), (v, (l, f, b)) in enumerate(states)
            k == i && l == j && abs(a-b) <= 2 || continue
            c = parse(BigInt, row[h+(f-1)*length(t[1][i+1])])
            z = c*p[a, b]
            A[a-b][u, v] = z
            A[b-a][v, u] = (-1)^(a-b)*z*g[v]//g[u]
        end
    end
    w = [x[u]*x[v]*g[v]//g[u] for u in 1:d, v in 1:d]
    metric(U, V) = dot(U, w .* V)
    phys(s) = binomial(4, 2+s)
    xz = sum(phys(s)*metric(A[s], A[s]) for s in -2:2)
    z2 = e = zero(B.Q)
    for s in -2:2, t in -2:2
        y = A[s]*A[t]
        n = phys(s)*phys(t)*metric(y, y)
        z2 += n
        e += s*t*n
        if s < 2 && t > -2
            e += phys(s)*phys(t)*(2-s)*(2+t)*metric(y, A[s+1]*A[t-1])
        end
    end
    return (dot(x, x)//B.SCALE^2, xz/B.SCALE^4, z2/B.SCALE^6, -e/B.SCALE^6)
end

@testset "bulk energy contractions in a product basis" begin
    B = Pilot.Bulk
    # Spins 0,1,2 with multiplicities 1,2,1. Include a nonsquare block of each type.
    t = Any[["2"], ["1", "3"], ["4"]]
    trial = Any[t, [["-3"], ["-2", "3", "3", "5"], ["4", "-5"], ["7"]]]
    @test B.contractions(trial) == explicit_bonds(trial)
    @test B.sufficient((1, 1, 1, 5), B.TARGET)
    @test !B.sufficient((1, 1, 1, -5), B.TARGET)
    @test !B.sufficient((2, 1, 1, 5), B.TARGET)
    @test !B.sufficient((1, 0, 0, 100), B.TARGET)
    t[2][1] = "0"
    @test_throws AssertionError B.contractions(trial)
    t[2][1] = "1"
    trial[2][2][2] = "2"
    @test_throws AssertionError B.contractions(trial)
    path = joinpath(@__DIR__, "..", "results", "bulk.json")
    @test B.check(path) == B.TARGET
end

@testset "open trial with singular, noncommuting marginal" begin
    a = [1.0 0 0; 1 -2 0; 0 0 0]
    A = [a', -a', a+a', a, a]
    X = Diagonal([0.3, 0.1, 1.0])
    B = [sqrt(X)*u*sqrt(X) for u in A]
    Y = sum(u*u' for u in B)
    Z = sum(u*X*u' for u in A)
    @test Y ≈ sum(u'*u for u in B)
    @test rank(Y) == 2 && !iszero(X*Y-Y*X)
    R = pinv(sqrt(Symmetric(Y)))
    V = [sqrt(X)*u*v*sqrt(X) for u in A for v in A]
    W = [u*R*v for u in B for v in B]
    @test sum(norm(w)^2 for w in W) ≈ tr(X*Z)
    @test sum(norm(v)^2 for v in V) ≈ tr(Z^2)
    @test sum(norm(v-w)^2 for (v, w) in zip(V, W)) <= norm(X-Z)^2
    # Compare both bonds of a three-site trial with the two-site marginal.
    flatten(v) = reduce(hcat, vec.(v))
    F = flatten(W)
    left = sum(begin
                   T = flatten([w*R*u for w in W])
                   T'*T
               end for u in B)
    right = sum(begin
                    T = flatten([u*R*w for w in W])
                    T'*T
                end for u in B)
    @test left ≈ F'*F
    @test right ≈ F'*F
end
