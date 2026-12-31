using SparseArrays
using IntervalArithmetic: interval, inf, sup

@testset "complement bound" begin
    # The last pair is degenerate. Keep only one copy, forcing the cap
    # on the discarded spectrum to cover a retained eigenvalue as well.
    A = sparse(Diagonal([0.0, 3.0, 8.0, 8.0]))
    V = Matrix{Float64}(I, 4, 4)[:, 4:4]
    r = S.enclose(A, V, [8.0], 8.001)
    @test 8.0 <= r.cap < 8.002
    @test r.omitted == 3
    @test r.error < 1e-10
    @test_throws PosDefException S.enclose(A, V, [8.0], 7.999)
    @test_throws ErrorException S.enclose(A, 2V, [8.0], 8.001)
    r = S.enclose(A, V, [8.25], 8.001)
    @test r.error >= 0.25
    r = S.enclose(A, zeros(4, 0), Float64[], 8.001)
    @test r.omitted == 4 && r.cap >= 8.0
end

@testset "nonorthogonal approximate basis" begin
    A = sparse(SymTridiagonal([0.0, 2.0, 5.0, 7.0], [1.0, 1.5, 0.5]))
    w, V = eigen(Symmetric(Matrix(A)))
    V[:, 1] += 0.01V[:, 3]
    H = BigFloat.(Matrix(A))
    # Independent high precision trace by Taylor series. ||H-8I||_2 <= 9.
    B = H-8I
    E = one(B)
    for k in 160:-1:1
        E = one(B)+B*E/k
    end
    for start in 1:4
        cut = start == 1 ? 0.0 : w[start-1]+0.01
        s = S.enclose(A, V[:, start:end], w[start:end], cut)
        h = S.heat(s, 1, interval(8.0); matrix_error = 0)
        @test inf(h) <= tr(E) <= sup(h)
    end
end

@testset "angular moments" begin
    # One auxiliary spin. Compare interval arithmetic with a full angular-block
    # calculation and allow for rounding in the latter.
    n = round(Int, sqrt(6.0)*2.0^42)
    a = S.bounded_moments([1], [0], [n], 1)
    r = S.moments((; s = [1], x = [0.0, n*2.0^-42]), 1)
    for name in (:rayleigh, :variance)
        b = a[name]
        @test inf(b) <= r[name] <= sup(b)
        @test sup(b)-inf(b) < 1e-8
    end
    @test_throws AssertionError S.bounded_moments([1], [0], [n], 0)
    @test_throws AssertionError S.bounded_moments([1], [128<<42], [n], 1)
end

@testset "insertions in the direct product basis" begin
    beta = 1
    n = round(Int, sqrt(6.0)*2.0^42)
    x = ([1<<42], [1<<42], [1<<42])
    r = S.bounded_modes([1], [0], [n], beta, x)
    a, b = direct(0, beta), direct(1, beta)
    for (q, l, k) in ((r.quintet, 2, 0), (r.positive, 1, 1), (r.negative, 1, 1))
        v = exp(-beta*S.SHIFT)*b.mode(l, k)/a.mode(l, k)
        @test inf(q) <= v <= sup(q)
        @test sup(q)-inf(q) < 1e-7
    end
    @test_throws ErrorException S.bounded_modes([1], [0], [n], beta, ([0], x[2], x[3]))
    @test inf(interval(Float64, pi)) < big(pi) < sup(interval(Float64, pi))
end

@testset "insertion error does not assume sorted proposals" begin
    s = [1, 1]
    b = (; s, t = S.R.tensors(s, 1, [0, 0, 0]), q = [0, -(1<<42)])
    sectors = S.checked_sectors(b, 0)
    t = first(x for x in sectors if length(x.w) > 1)
    reversed = S.CheckedSector(t.T, reverse(t.w), reverse(t.V; dims = 2), t.eta, t.delta)
    A = spdiagm(ones(length(t.w)))
    @test maximum(t.w) > minimum(t.w)
    @test S.pair_error(t, t, A, 3, 0.0) == S.pair_error(reversed, reversed, A, 3, 0.0)
end
