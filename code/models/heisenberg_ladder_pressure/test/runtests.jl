# Unit and regression tests. From the repository root:
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/test/runtests.jl
using Random, Test, IntervalArithmetic
include(joinpath(@__DIR__, "..", "src", "LadderPressure.jl"))
const P = LadderPressure
using .LadderPressure: Comparison, Q
using .Comparison: Grid

@testset "capped power sums" begin
    # Σ w^r ≤ C^r + m^{1−r} (S − C)₊^r when the second weight occurs m times, the largest weight
    # is at most C and the sum at most S (METHOD.md, Section 2).
    rng = MersenneTwister(1)
    for m in (1, 3), _ in 1:2000
        second = rand(rng)
        w = [second + rand(rng); fill(second, m); second .* rand(rng, rand(rng, 0:6))]
        r = 1 + 4rand(rng)
        C = w[1] * (1 + rand(rng, (0.0, 0.3)) * rand(rng))
        S = sum(w) * (1 + rand(rng, (0.0, 0.5)) * rand(rng))
        @test sum(w .^ r) <= (C^r + m^(1 - r) * max(0.0, S - C)^r) * (1 + 1e-12)
    end
end

@testset "sector masses concentrated at the cap" begin
    rng = MersenneTwister(2)
    for _ in 1:500
        q, n = 12, rand(rng, 14:2:60)
        v = 0.5 + rand(rng)
        λ = v .* rand(rng, rand(rng, 1:8))
        mass = sum(λ .^ q) * (1 + rand(rng))
        a = (; q, traces = Dict{Int,Any}(), caps = (Q(v), Q(v), Q(v)),
            masses = (Q(mass), Q(mass), Q(mass)))
        @test 6 * sum(λ .^ n) <= sup(P.shifted_trace(a, n)) * (1 + 1e-12)
    end
end

# Independent cells with levels 0 and Δ (three times): Z_n(t) = (1 + 3 e^{−tΔ})^n is a power sum
# in both directions, the second thermal weight occurs 3n times, and the ground energy vanishes.
@testset "comparison on independent cells" begin
    Δ = big"2.0"
    g = Grid(8, 400, 100, 60, Q(6), 80)
    exact(n, t) = expm1(n * log1p(3 * exp(-BigFloat(t) * Δ)))
    base = [exact(n, g.times[1]) * (1 + big"1e-30") for n in g.lengths]
    x, y = Comparison.search(g, Float64.(base))
    _, steps = Comparison.propose_steps(g, Float64.(base), Float64.(x), Float64.(y))
    a = Comparison.verify(g, base, x, y, steps)
    @test all(a[i, j] >= exact(g.lengths[i], g.times[j])
        for i in eachindex(g.lengths), j in eachindex(g.times))
    @test all(y[j] * g.times[j] >= log1p(3 * exp(-BigFloat(g.times[j]) * Δ))
        for j in eachindex(g.times))
    e1, e2 = Comparison.seed_excess(g, a)
    @info "toy seed excess" Float64(e1) Float64(e2)
    @test 0 < e1 < e2 < 1e-10
    @test Comparison.interpolate(g, a, Q(1))   # the n cells at Δ are charged to three levels
    @test_throws ErrorException Comparison.interpolate(g, a, Q(21, 10))
    # Lowered rates and foreign predecessors are rejected.
    k = length(y) ÷ 2
    @test_throws ErrorException Comparison.verify(g, base, x, [y[1:k-1]; y[k] / 2; y[k+1:end]],
        steps)
    bad = copy(steps)
    bad[3, 4] = (2, 3)
    @test_throws ErrorException Comparison.verify(g, base, x, y, bad)
    @test_throws ErrorException Comparison.verify(g, base, [x[1:end-1]; x[end-1]], y, steps)
    @test_throws ErrorException Comparison.verify(g, -base, x, y, steps)
end

@testset "grid" begin
    for (id, p) in P.POINTS
        g = P.grid(p)
        @test issorted(g.lengths) && all(iseven, g.lengths) && allunique(g.lengths)
        @test first(g.lengths) == p.start && last(g.lengths) == P.end_ring(p)
        @test p.seed in g.lengths && 2p.seed in g.lengths && Q(p.beta) in g.times
        @test first(g.times) == p.base && issorted(g.times)
        @test all(u -> u >= maximum(P.source(p).tails), p.bridge)
        @test p.start > maximum(P.Source.partial_rings(P.source(p)))
        @test p.shift >= P.source(p).κ
    end
end

@testset "stored certificates" begin
    for id in sort!(collect(keys(P.POINTS)))
        path = P.certificate_path(id)
        isfile(path) || continue
        p = P.POINTS[id]
        d = P.read_exact_json(path)
        @test P.parse_rational(d["gap_lower_bound"]) == p.claim
        @test d["lengths"]["L0"] == "4"
        @test length(d["thermal_rates"]) == length(P.grid(p).lengths)
        @test P.parse_rational(d["thermal_rates"][end]) == 0
        @test P.parse_rational(d["seed"]["eps_t"]) == p.defects[2]
    end
end
