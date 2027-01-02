# Auxiliary spin one at each end. Diagonalize by total magnetization only,
# bypassing angular recoupling, the free-half split and the Schur test.
function magnetic_trace(k, beta, c)
    a, b = spin(1), spin(2)
    cell = [a; fill(b, k); a]
    function site(i, f)
        return kron((sparse(h == i ? f(v) : v.id) for (h, v) in enumerate(cell))...)
    end
    Z = [site(i, v -> v.z) for i in eachindex(cell)]
    L = [site(i, v -> v.up) for i in eachindex(cell)]
    H = sum(begin
                y = L[i]*L[i+1]'
                f = (i == 1 || i == k+1) ? c : 1.0
                f*(Z[i]*Z[i+1]+(y+y')/2)
            end for i in 1:(k+1))
    w = diag(sum(Z))
    E = Float64[]
    for m in unique(w)
        ids = findall(==(m), w)
        append!(E, eigvals!(Symmetric(Matrix(H[ids, ids]))))
    end
    @test length(E) == 9*5^k
    return sum(exp.(-beta .* (E .+ k*S.SHIFT)))
end

@testset "one power iteration in a magnetic basis" begin
    beta = 12
    v = round(Int, sqrt(6.0)*2.0^42)
    a = S.krylov_moments([1], [0], [v], beta)
    t = v*2.0^-42/sqrt(6.0)
    x, y, z = (magnetic_trace(k, beta, t) for k in 2:4)
    for (r, u) in ((a.rayleigh, y/x), (a.variance, z/x-(y/x)^2))
        @test inf(r) <= u <= sup(r)
        @test sup(r)-inf(r) < 1e-5
    end
    @test_throws AssertionError S.krylov_moments([1], [0], [v], 0)
end

@testset "Schur residual and complementary spectrum" begin
    # The update is the identity on the first coordinate.
    A = sparse(Diagonal([0.75, -1.0, -2.0]))
    parts = [(1, 1, ones(1, 1))]
    V = zeros(0, 3)
    X = [0.8 0.0 0.0]
    s = S.verify_schur(A, V, parts, 1.0, X, 1)
    @test 4//5 <= s < 81//100
    @test_throws AssertionError S.verify_schur(A, V, parts, 1.0, zero(X), 1)
    @test_throws AssertionError S.verify_schur(A, V, parts, 0.5, X, 1)
end
