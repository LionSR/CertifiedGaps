# Unit and regression tests. From the repository root:
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/test/runtests.jl
using LinearAlgebra, Random, Test, IntervalArithmetic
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
    none = zeros(length(g.lengths), length(g.times))
    band = fill(Comparison.ball(0), size(none))
    x, y = Comparison.search(g, Float64.(base), none)
    _, steps = Comparison.propose_steps(g, Float64.(base), none, Float64.(x), Float64.(y))
    a = Comparison.verify(g, base, band, x, y, steps)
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
    @test_throws ErrorException Comparison.verify(g, base, band, x,
        [y[1:k-1]; y[k] / 2; y[k+1:end]], steps)
    bad = copy(steps)
    bad[3, 4] = (2, 3)
    @test_throws ErrorException Comparison.verify(g, base, band, x, y, bad)
    @test_throws ErrorException Comparison.verify(g, base, band, [x[1:end-1]; x[end-1]], y,
        steps)
    @test_throws ErrorException Comparison.verify(g, -base, band, x, y, steps)
end

# Lemma 2 of METHOD.md on random lists: a ground weight, a triplet, and further weights with
# lower bounds, in a normalization that is off by an unknown factor d ≤ 1.
@testset "subtracted lower bounds" begin
    rng = MersenneTwister(4)
    for _ in 1:4000
        d = rand(rng, (1.0, rand(rng)))
        u = 0.3 * rand(rng)
        lower = u .* rand(rng, rand(rng, 0:5)) .* rand(rng, (0.0, 1.0))
        others = lower .+ (u .- lower) .* rand(rng, length(lower))
        g = 1 + rand(rng)
        w = d .* [g; u; u; u; others]
        S = sum(w) / d * (1 + rand(rng, (0.0, 0.2)) * rand(rng))
        S <= 4 || continue
        C = d * g * (1 + rand(rng, (0.0, 0.2)) * rand(rng))
        r = 1 + 3rand(rng)
        bound = C^r + 3 * (max(0.0, S - sum(lower) - C) / 3)^r + sum(lower .^ r; init = 0.0)
        @test sum(w .^ r) <= bound * (1 + 1e-12)
    end
end

# The state with one insertion at momentum π + 2πl/n, built amplitude by amplitude on rings of
# four and six rungs, against the enclosures of `Momenta`.
@testset "momentum trials against dense vectors" begin
    c = P.Source.couplings(3 // 2)
    m, d = c.cell.charge, 4
    q = [0, 1, -1, 0, 1]
    w = length(q)
    rng = MersenneTwister(3)
    entry() = round(randn(rng) * 2^10) / 2^10
    A = [[m[s] == q[i] - q[j] ? entry() : 0.0 for i in 1:w, j in 1:w] for s in 1:d]
    B = [[m[s] == q[i] - q[j] + 1 ? entry() : 0.0 for i in 1:w, j in 1:w] for s in 1:d]
    shift = Q(1, 4)
    for n in (4, 6)
        t = P.Momenta.correlations((A, B, q), c.h, shift, [n])
        cells(x) = [(x ÷ d^(j - 1)) % d + 1 for j in 1:n]
        code(s) = sum((s[j] - 1) * d^(j - 1) for j in 1:n)
        H = zeros(d^n, d^n)
        for x in 0:d^n-1, j in 1:n
            s, k = cells(x), mod1(j + 1, n)
            for a in 1:d, b in 1:d
                v = c.h[d*(a-1)+b, d*(s[j]-1)+s[k]]
                v == 0 && continue
                s2 = copy(s)
                s2[j], s2[k] = a, b
                H[code(s2)+1, x+1] += v
            end
        end
        amplitude(j, x) = (s = cells(x); tr(prod(k == j ? B[s[k]] : A[s[k]] for k in 1:n)))
        states = [[amplitude(j, x) for x in 0:d^n-1] for j in 1:n]
        @test all(x -> states[1][x+1] == 0 || sum(m[cells(x)]) == 1, 0:d^n-1)
        low = eigvals(Symmetric(H))
        for l in 1:(n÷2-1)
            ψ = sum(cis(-(π + 2π * l / n) * (j - 1)) * states[j] for j in 1:n)
            e = real(dot(ψ, H * ψ)) / real(dot(ψ, ψ)) + n * Float64(shift)
            r = P.Momenta.rayleigh(t, n, l)
            @test inf(r) - 1e-9 <= e <= sup(r) + 1e-9
            @test diam(r) < 1e-8
            @test sup(r) >= low[1] + n * Float64(shift)
        end
        @test_throws ErrorException P.Momenta.rayleigh(t, n, n ÷ 2)
    end
    @test_throws Exception P.Momenta.read_trial(P.magnon_path("missing"), m)
end

# Floating-point illustration of Section 6 of METHOD.md on rings of four and six rungs: the
# ground state is a singlet with momentum zero, and the first excited level is a triplet with
# momentum π. The certificate relies on the proof, not on this test.
@testset "triplet at the gap has momentum π (dense, floating point)" begin
    d = 4
    for J in (1, 2), n in (4, 6)
        c = P.Source.couplings(J)
        m = c.cell.charge
        cells(x) = [(x ÷ d^(j - 1)) % d + 1 for j in 1:n]
        code(s) = sum((s[j] - 1) * d^(j - 1) for j in 1:n)
        H = zeros(d^n, d^n)
        for x in 0:d^n-1, j in 1:n
            s, k = cells(x), mod1(j + 1, n)
            for a in 1:d, b in 1:d
                v = c.h[d*(a-1)+b, d*(s[j]-1)+s[k]]
                v == 0 && continue
                s2 = copy(s)
                s2[j], s2[k] = a, b
                H[code(s2)+1, x+1] += v
            end
        end
        shifted = [code(circshift(cells(x), 1)) + 1 for x in 0:d^n-1]
        translate(ψ) = (φ = similar(ψ); φ[shifted] = ψ; φ)
        charge = [sum(m[cells(x)]) for x in 0:d^n-1]
        F = eigen(Symmetric(H))
        E, V = F.values, F.vectors
        @test E[2] - E[1] > 1e-3
        @test maximum(abs, E[2:4] .- E[2]) < 1e-9 && E[5] - E[2] > 1e-6
        ground = V[:, 1]
        @test dot(ground, translate(ground)) ≈ 1 atol = 1e-9
        @test all(x -> abs(ground[x]) < 1e-9 || charge[x] == 0, eachindex(ground))
        sector = findall(==(1), charge)
        G = eigen(Symmetric(H[sector, sector]))
        @test G.values[1] ≈ E[2] atol = 1e-9
        @test G.values[2] - G.values[1] > 1e-6
        ψ = zeros(d^n)
        ψ[sector] = G.vectors[:, 1]
        @test dot(ψ, translate(ψ)) ≈ -1 atol = 1e-9
    end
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
