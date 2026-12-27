# Floating-point checks for general-spin-gap.tex. They are diagnostics, not certificates.
# Run from the repository root (standard library only):
#   julia supplementary/general-spin/checks.jl
using LinearAlgebra, Random, SparseArrays, Test

const TOL = 1e-9

"Spin matrices `[Sx, Sy, Sz]` of spin `twoS/2` in the basis of decreasing magnetization."
function spin(twoS)
    S = twoS / 2
    m = [S - k for k in 0:twoS]
    raise = zeros(ComplexF64, twoS + 1, twoS + 1)
    for k in 2:twoS+1
        raise[k-1, k] = sqrt(S * (S + 1) - m[k] * (m[k] + 1))
    end
    [(raise + raise') / 2, (raise - raise') / 2im, Matrix{ComplexF64}(Diagonal(m))]
end

"The one-site operator `A` acting on site `j` of a system with local dimensions `dims`."
function site(A, j, dims)
    left, right = prod(dims[1:j-1]), prod(dims[j+1:end])
    kron(sparse(1.0I, left, left), sparse(A), sparse(1.0I, right, right))
end

"Heisenberg Hamiltonian with spins `twoS[x]/2` and bonds `(x, y, J)`, as a real sparse matrix."
function heisenberg(twoS, bonds)
    dims = twoS .+ 1
    ops = [[site(A, x, dims) for A in spin(twoS[x])] for x in eachindex(twoS)]
    real(sum(J * ops[x][a] * ops[y][a] for (x, y, J) in bonds for a in 1:3))
end

"The two lowest levels of `H` in each magnetization sector, keyed by twice the magnetization."
function sector_levels(H, twoS)
    dims = twoS .+ 1
    total = sum(site(spin(twoS[x])[3], x, dims) for x in eachindex(twoS))
    M = round.(Int, 2 * real(diag(total)))
    levels(k) = eigvals(Symmetric(Matrix(H[M.==k, M.==k])))
    Dict(k => first(levels(k), 2) for k in unique(M))
end

"Smallest value of e_{m,2} - (e_{m-1} + e_{m+1})/2 over all sectors where it is defined."
function ordering_slack(e)
    top = maximum(keys(e))
    minimum(e[k][2] - (e[k-2][1] + e[k+2][1]) / 2 for k in keys(e) if abs(k) < top)
end

ring(n) = [(j, mod1(j + 1, n), 1.0) for j in 1:n]

@testset "Theorem 1: triplet first" begin
    rings = [(1, 4), (1, 6), (1, 8), (1, 10), (2, 4), (2, 6), (3, 4), (3, 6),
             (4, 4), (5, 4), (6, 4)]        # (twice the spin, ring length)
    for (twoS, n) in rings
        e = sector_levels(heisenberg(fill(twoS, n), ring(n)), fill(twoS, n))
        @test ordering_slack(e) > -TOL
        @test e[0][1] < e[2][1] - TOL        # unique singlet ground state
        @test e[0][2] > e[2][1] - TOL        # nothing in between it and the lowest triplet
    end
    rng, tested = MersenneTwister(1), 0
    while tested < 200
        nA, nB = rand(rng, 1:3), rand(rng, 1:3)
        n, twoS = nA + nB, rand(rng, 1:3, nA + nB)
        prod(twoS .+ 1) > 800 && continue
        bonds = [(x, y, -log(rand(rng))) for x in 1:nA for y in nA+1:n if rand(rng) < 0.75]
        adjacency = zeros(Int, n, n)
        for (x, y, _) in bonds
            adjacency[x, y] = adjacency[y, x] = 1
        end
        all((I + adjacency)^n .> 0) || continue      # the theorem assumes a connected graph
        @test ordering_slack(sector_levels(heisenberg(twoS, bonds), twoS)) > -TOL
        tested += 1
    end
end

@testset "Theorem 3: f(-Hv) = x.y for spin 1 and three two-site cells" begin
    epsilon(a, b, c) = (a - b) * (b - c) * (c - a) / 2
    G = [[-epsilon(a, b, c) for b in 1:3, c in 1:3] for a in 1:3]     # real antisymmetric i S^a
    dims, one3 = fill(3, 6), Matrix(1.0I, 3, 3)
    minus_H = sum(site(G[a], j, dims) * site(G[a], mod1(j + 1, 6), dims) for a in 1:3 for j in 1:6)
    rng = MersenneTwister(2)
    orthogonal(v) = (f = randn(rng, 9); f - dot(f, v) / dot(v, v) * v)
    for _ in 1:20
        v, w, u = randn(rng, 9), randn(rng, 9), randn(rng, 9)
        f, g = orthogonal(v), orthogonal(w)
        x = [f' * kron(one3, G[a]) * v for a in 1:3]
        y = [g' * kron(G[a], one3) * w for a in 1:3]
        lhs = kron(f, g, u / dot(u, u))' * (minus_H * kron(v, w, u))
        @test isapprox(lhs, dot(x, y); atol = 1e-8)
    end
end

"The map rho -> X rho Y on column-stacked matrices."
super(X, Y) = Matrix(kron(transpose(Y), X))

"Cell spins of `L` cells, acting on one tensor factor of End(V)."
cell_spins(twoS, L) = [[site(A, c, fill(twoS + 1, L)) for A in spin(twoS)] for c in 1:L]

"sum_a X_a rho Y_a for two lists of three operators."
pair(X, Y) = sum(super(X[a], Y[a]) for a in 1:3)

"-H of the periodic ladder in the completely positive form of the note."
function ladder_generator(twoS, L, Jr, Jl)
    S = cell_spins(twoS, L)
    bond(c) = (T = S[c] .+ S[mod1(c + 1, L)]; pair(T, T))
    (Jr - 2Jl) * sum(pair(S[c], S[c]) for c in 1:L) + Jl * sum(bond(c) for c in 1:L)
end

"Choi matrix of a map on D x D matrices."
choi(E, D) = reshape(permutedims(reshape(E, D, D, D, D), (1, 3, 2, 4)), D^2, D^2)
choi_min(E, D) = minimum(eigvals(Hermitian(choi(E, D))))

@testset "Ladder form and position of the chain" begin
    for (twoS, L) in ((1, 4), (2, 2))
        A(c) = 2 * mod1(c, L) - 1
        B(c) = 2 * mod1(c, L)
        bonds = vcat([(A(c), B(c), 2.2) for c in 1:L], [(A(c), B(c + 1), 1.0) for c in 1:L],
                     [(A(c + 1), B(c), 1.0) for c in 1:L])
        H = heisenberg(fill(twoS, 2L), bonds)
        G = ladder_generator(twoS, L, 2.2, 1.0)
        @test eigvals(Hermitian(-G)) ≈ eigvals(Symmetric(Matrix(H)))
    end
    for (twoS, L) in ((1, 4), (2, 3))
        S = cell_spins(twoS, L)
        next(c) = mod1(c + 1, L)
        odd = sum(pair(S[next(c)], S[c]) - pair(S[c], S[next(c)]) for c in 1:L) / 2
        G = ladder_generator(twoS, L, 1.0, 0.5) + odd
        H = heisenberg(fill(twoS, 2L), ring(2L))
        @test eigvals(Hermitian(-G)) ≈ eigvals(Symmetric(Matrix(H)))
    end
end

@testset "Complete positivity holds exactly for J_perp >= 2 J_par" begin
    lowest(ratio) = choi_min(exp(0.05 * ladder_generator(1, 4, ratio, 1.0)), 16)
    @test all(lowest(ratio) < -1e-3 for ratio in (1.6, 1.9))
    @test all(lowest(ratio) > -1e-12 for ratio in (2.0, 2.1, 2.4))
end

@testset "Lemma 5: the refreshed part of exp(xD) is of order x^(2s)" begin
    for twoS in 1:4
        S = spin(twoS)
        ratio(x) = choi_min(exp(x * pair(S, S)), twoS + 1) / x^twoS
        @test ratio(0.01) > 0
        @test isapprox(ratio(0.01), ratio(0.005); rtol = 0.05)
    end
end

"Orthonormal rank-`k` tensors in End(V), from the highest weight by repeated lowering."
function tensors(S, k)
    raise, lower = S[1] + im * S[2], S[1] - im * S[2]
    T = [normalize(raise^k)]
    for _ in 1:2k
        push!(T, normalize(lower * T[end] - T[end] * lower))
    end
    T
end

@testset "Lemma 10: Takhtajan-Babujian bonds are reflection positive" begin
    for twoS in 2:2:10
        S, N, s = spin(twoS), twoS + 1, twoS / 2
        F = eigen(Hermitian(sum(kron(A, A) for A in S)))
        j = [round(Int, (sqrt(1 + 4 * (2x + 2s * (s + 1))) - 1) / 2) for x in F.values]
        h = F.vectors * Diagonal([sum(1 / k for k in 1:l; init = 0.0) for l in j]) * F.vectors'
        # In the real basis conj(T) = (-1)^k T for Hermitian rank-k tensors.
        rhs = sum((-1)^k * N / (2k * (k + 1)) * kron(T, T') for k in 1:twoS for T in tensors(S, k))
        difference = -h - rhs
        @test norm(difference - tr(difference) / N^2 * I) < TOL
    end
end
