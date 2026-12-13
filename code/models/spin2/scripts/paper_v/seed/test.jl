# Lightweight checks independent of the external JSON files. Run in --project=code/julia.
using Test, LinearAlgebra, SparseArrays
include("run.jl")
const S = FiniteSpectra

# An independent magnetic-basis calculation on a four-site ring, using one twisted
# closing bond instead of a distributed phase. Floating point is only a regression oracle.
function direct_levels(n, a, m)
    words = filter(w -> sum(digits(w; base = 5, pad = n)) == m + 2n, 0:(5^n-1))
    ids = Dict(w => i for (i, w) in enumerate(words))
    H = zeros(ComplexF64, length(words), length(words))
    for (i, w) in enumerate(words)
        z = digits(w; base = 5, pad = n) .- 2
        for j in 1:n
            h = mod1(j + 1, n)
            x, y = z[j], z[h]
            H[i, i] += x * y + 4.761248
            x < 2 && y > -2 || continue
            t = w + 5^(j - 1) - 5^(h - 1)
            phase = j == n ? cispi((0, 1, 2//3)[a+1]) : 1
            hop = phase * sqrt((6 - x * (x + 1)) * (6 - y * (y - 1))) / 2
            H[ids[t], i] += hop
            H[i, ids[t]] += conj(hop)
        end
    end
    return eigvals(Hermitian(H))
end

@testset "Twisted blocks and directed scalar sums" begin
    o = S.basis(4)
    for a in 0:2, m in 0:8
        levels =
            sort!(reduce(vcat, [eigvals(Symmetric(Matrix(S.assemble(o, m, k, a)))) for k in 0:3]))
        @test levels ≈ direct_levels(4, a, m) atol = 1e-10
    end
    for x in (-73, -72, -40, -1, 0, 1, 17, 100, 512)
        lo, hi = S.exp_interval(x, 1)
        @test lo <= exp(BigFloat(x)) * S.GRID <= hi
    end
    @test S.unit_phase(32, 32) == -1
    @test S.unit_phase(-3, 8) ≈ cispi(-3 / 8)
    @test_throws AssertionError S.dyadic([[1]], zeros(Int, 1, 1), 1)
    @test_throws AssertionError S.direct(((1, 2), (0, 1), (0, 1)))
end

@testset "Omitted spectrum check" begin
    H = spdiagm(0 => vcat(2.0, fill(20.0, 160)))
    @test S.certify(H) == [2 * 10^9]
    @test_throws PosDefException S.check_complement(H, Float64[], zeros(161, 0))
    @test_throws AssertionError S.check_columns(H, [3.0], Matrix{Float64}(I, 161, 1))
    @test_throws AssertionError S.check_columns(H, [2.0], zeros(161, 1))
    @test isempty(S.certify(spdiagm(0 => fill(20.0, 161))))
end

@testset "Appendix A and direct trial contractions" begin
    estimates = map(u -> (0//1, u), S.SEED_CAPS)
    @test S.direct(estimates) <= S.SEED_UPPER
    # Bond dimension one gives a single insertion on a uniform m=0 background.
    # The staggered charge-two state has one m=-2 defect with no hopping. The
    # twisted charge-one state has hopping 3 and energy 6 cos(π/n).
    n = 4
    for (k, T, base) in ((0, Float64, 3), (1, ComplexF64, 2), (n+1, ComplexF64, 2))
        tensors = [fill(T(i == 4-j && (k != 0 || j != 2)), 1, 1) for i in 1:5, j in 1:base]
        g = S.Trial(n, k, base, Dict(0 => [CartesianIndex(1, 1)]), tensors)
        l, u = S.trial_interval(g)
        exact = k == 0 ? 0 : 6cospi(BigFloat(k)/n)
        @test l <= exact <= u
        @test u-l < 1//10^8
    end
end
