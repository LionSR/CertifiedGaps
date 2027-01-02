include(joinpath(@__DIR__, "..", "src", "ProjectedGap.jl"))

@testset "two oriented comparisons and the ordinary seed" begin
    G = ProjectedGap
    g = G.grid()
    @test isnothing(G.transverse())
    @test isnothing(G.windows(g))
    seed = G.ordinary(g)
    @test seed["n0"] == "139968"
    @test seed["beta0"] == "18225//1"
    @test Pilot.parse_rational(seed["eps_s"]) == 20g.w^16
    @test seed["eps_s"] == seed["eps_t"]
    @test Pilot.parse_rational(seed["gap_lower_bound"]) == 3//200
    # Reject a larger initial mass, and separately a looser cap from
    # the opposite orientation. Both tests keep the other edges fixed.
    U, V = copy(g.U), copy(g.V)
    U[1] += 1//1000
    @test_throws AssertionError G.crossing(g.x, g.t, U, g.V, 2)
    V[3] += 1//1000
    @test_throws AssertionError G.crossing(g.x, g.t, g.U, V, 2)
    U[1] = g.U[1]
    U[3] += 1//1000
    @test_throws AssertionError G.crossing(g.t, g.x, g.V, U, 2)
end

@testset "recovering ordinary weights on four sites" begin
    # Use the exact finite ground energy as shift. The ground term is
    # then one, making the comparison most sensitive at low temperature.
    n = 4
    h, m = small_seed(n, 0)
    twisted, _ = small_seed(n, pi)
    sectors = [findall(==(j), m) for j in 0:(2n)]
    energies(A) = [eigvals(Hermitian(A[ids, ids])) for ids in sectors]
    v, z = energies(h), energies(twisted)
    e = minimum(first(v))
    @test e ≈ -20+4*4.761248 atol = 1e-11
    @test first(v[2])-e ≈ 1 atol = 1e-11
    for t in (0.01, 0.25, 1.0, 3.0)
        weights(w) = [sum(exp.(-t*(p .- e))) for p in w]
        y, u = weights(v), weights(z)
        ordinary = 2sum(y)-y[1]
        # At fixed magnetic weight j >= 0, each multiplet of spin at
        # least j contributes once. Take differences to recover spin one.
        triplets = y[2]-y[3]
        odd = sum(u[2:2:end])
        invariant = ordinary-3sum(y[2:2:end])
        @test triplets > 0
        @test y[2] <= exp(24t/n)*u[2]
        @test ordinary-1-3triplets <= 7*(invariant-1)
        @test ordinary-1 <= max(7, 2exp(24t/n))*(invariant+3odd-1)
    end
end
