using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "Spatial.jl"))
const S = Spatial

function spin(j)
    z = Matrix(Diagonal(Float64.(-j:j)))
    up = diagm(-1 => [sqrt((j-m)*(j+m+1)) for m in -j:(j-1)])
    return (; z, up, id = one(z), halfturn = diagm([(-1.0)^m for m in -j:j]))
end

# Direct product basis, independent of all angular reduction and swap parity.
function direct(k, beta)
    a = spin(1)
    b = spin(2)
    cell = [a; fill(b, k); a]
    function site(i, f)
        return kron((h == i ? f(c) : c.id for (h, c) in enumerate(cell))...)
    end
    Z = [site(i, c -> c.z) for i in eachindex(cell)]
    L = [site(i, c -> c.up) for i in eachindex(cell)]
    H = sum(Z[i]*Z[i+1]+(L[i]*L[i+1]'+L[i]'*L[i+1])/2 for i in 1:(k+1))
    w, U = eigen(Symmetric(-H))
    mass = sum(exp.(beta*w))
    G = kron((c.halfturn for c in cell)...)
    function mode(l, r)
        op(c) = l == 2 ? c.z^2-2c.id/3 : (iszero(r) ? c.z : (c.up+c.up')/2)
        A = U'*(iszero(r) ? one(G) : G)*site(1, op)*U
        B = U'*site(k+2, op)*U
        f = r*pi/beta
        y = 0.0
        for i in eachindex(w), j in eachindex(w)
            d = w[i]-w[j]
            a, b = exp(beta*w[i]), exp(beta*w[j])
            g = iszero(r) ? (abs(d) < 1e-10 ? beta*a : (a-b)/d) : d*(a+b)/(d*d+f*f)
            y += A[i, j]*B[j, i]*g
        end
        return y
    end
    return (; mass, mode)
end

@testset "spin-one auxiliary ends in a product basis" begin
    beta = 0.8
    trial = (; s = [1], x = [0.0, sqrt(6.0)])
    a, b, c = (direct(k, beta) for k in 0:2)
    scale = exp(-beta*S.SHIFT)
    r = S.moments(trial, beta)
    @test r.rayleigh ≈ scale*b.mass/a.mass rtol = 1e-11
    @test r.variance ≈ scale^2*c.mass/a.mass-r.rayleigh^2 atol = 1e-12
    m = S.modes(trial, beta)
    for (t, l, k) in ((m.triplet, 1, 0), (m.quintet, 2, 0),
                      (m.first, 1, 1), (m.third, 1, 3))
        @test t.low.value ≈ t.high.value atol = 1e-13
        @test t.low.value ≈ scale*b.mode(l, k)/a.mode(l, k) rtol = 1e-10
    end
end

@testset "gradients and trial optimization" begin
    s = [0, 1, 1, 2]
    n = length(s)+length(S.layout(s, 1).pairs)
    x = sin.(1:n)
    g = S.geometry(s)
    b = S.dyadic((; s, x))
    for k in 0:1, (u, t) in zip(g[k+1], S.sectors(s, k))
        H = S.R.matrix(t, t, b.t; q = b.q)
        @test S.evaluate!(u, x) ≈ Matrix(H) atol = 1e-11
    end
    beta = 1.5
    v, d = S.loss(g, x, beta; cutoff = Inf)
    for i in eachindex(x)
        delta = zeros(n)
        delta[i] = 1e-5
        a, c = (first(S.loss(g, x+h, beta; cutoff = Inf)) for h in (delta, -delta))
        @test d[i] ≈ (a-c)/2e-5 atol = 1e-8
    end
    metric = S.metric(s, x, beta)
    @test eigmin(metric) > -1e-12
    @test norm(metric*[ones(length(s)); zeros(n-length(s))]) < 1e-11
    r = S.optimize((; s, x), beta, 5)
    @test first(S.loss(g, r.x, beta; cutoff = Inf)) < v
end

@testset "tracked tensor" begin
    h = S.HalfChain.boundary()
    @test h.energy ≈ -4.761246333501045 atol = 1e-11
    @test dot(2h.s .+ 1, diag(h.density)) ≈ 1.0
    @test h.h ≈ h.h' atol = 1e-8
    @test_throws ArgumentError S.HalfChain.truncate_boundary(h, 0)
    t = S.initial(S.HalfChain.truncate_boundary(h, 18))
    @test sum(2t.s .+ 1) == 78
    @test exp(-7*first(S.loss(S.geometry(t.s), t.x, 7))) ≈
        1.0180720642*exp(7*1.7e-6) atol = 1e-8
end

@testset "spin-two reflection positivity" begin
    (; L, D) = S.reflection()
    @test eltype(first(L)) == Rational{BigInt}
    @test length(L) == 3 && size(D) == (5, 5)
    X = Diagonal(sqrt.(Float64.(diag(D))))
    G = [X*Float64.(u)/X for u in L]
    @test all(g -> g ≈ -g', G)
    h = -sum(kron(g, g) for g in G)
    levels = [-6.0, -5, -3, 0, 4]
    @test eigvals(Symmetric(h)) ≈ levels[
        vcat([fill(j, 2j-1) for j in 1:5]...)] atol = 1e-12
end

include("trace_bounds.jl")
include("krylov.jl")

include("comparison.jl")

include("coupled.jl")
include("initial.jl")
include("directcharged.jl")
include("thermal.jl")
include("thermal_search.jl")
include("bulk.jl")
include("long.jl")
include("twists.jl")
include("projected.jl")
