using Test, LinearAlgebra
using CertifiedGaps, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.ExactDiagonalization
using Nemo: ZZ, matrix

include(joinpath(@__DIR__, "..", "src", "KondoNecklace.jl"))
using .KondoNecklace
const K = KondoNecklace

# The ring built from tensor products, independently of `RingModel` and its symmetry blocks.
function dense_ring(D, J, L)
    x, a, z = Float64.(K.X), Float64.(K.A), Float64.(K.Z)
    place(ops) = reduce(kron, [get(ops, i, Matrix(1.0I, 2, 2)) for i in 1:2L])
    H = zeros(4^L, 4^L)
    for j in 1:L
        t, next, S = 2j - 1, 2mod1(j + 1, L) - 1, 2j
        for (o, w, k) in ((x, 1, J), (a, -1, -J), (z, D, J))
            H .+= w * place(Dict(t => o, next => o)) + k * place(Dict(t => o, S => o))
        end
    end
    return H
end

@testset "Kondo necklace" begin
    @testset "exact reflection positivity" begin
        for D in (0 // 1, 1 // 2, 1 // 1, 2 // 1), J in (-1 // 1, 1 // 10, 1 // 1)
            m = K.necklace_model(D, J)
            @test verify_rp(m, K.necklace_rp(m, D))
        end
        @test_throws ArgumentError K.necklace_rp(K.necklace_model(-1 // 2, 1 // 1), -1 // 2)
    end

    @testset "spectrum against dense tensor products" begin
        for (D, J) in ((0 // 1, 4 // 5), (1 // 1, 1 // 1), (1 // 2, 2 // 1))
            m = K.necklace_model(D, J)
            dense = eigvals(Symmetric(dense_ring(D, J, 4)))
            @test maximum(abs, sort(float_ring_spectrum(m, 4).E) - dense) < 1e-11
        end
    end

    @testset "strong coupling" begin
        # First order in the chain coupling: triplet band J + cos(k)/2, with minimum J - 1/2.
        E = sort(float_ring_spectrum(K.necklace_model(1 // 1, 100 // 1), 4).E)
        @test abs(E[2] - E[1] - 99.5) < 0.05
    end

    @testset "integer contraction against dense vectors" begin
        L, D, J = 4, 1 // 2, 3 // 4
        dims = [1, 3, 4, 3, 1]
        entry(i, s, l, r) = mod(7i + 5s + 3l * r + l + 2r, 9) - 4
        raw = [[[entry(i, s, l, r) for l in 1:dims[i], r in 1:dims[i+1]] for s in 1:4] for i in 1:L]
        exact = K.TrialEnergy.energy_upper([[matrix(ZZ, a) for a in site] for site in raw],
            K.Q(D), K.Q(J))
        pos = K.TrialEnergy.folded_positions(L)
        psi = zeros(4^L)
        for (n, config) in enumerate(Iterators.product(ntuple(_ -> 1:4, L)...))
            line = reverse(config)                  # cell 1 is the slowest index, as in dense_ring
            s = zeros(Int, L)
            s[pos] .= line
            psi[n] = only(reduce(*, [raw[i][s[i]] for i in 1:L]))
        end
        H = dense_ring(D, J, L)
        @test Float64(exact) ≈ dot(psi, H * psi) / dot(psi, psi)
        @test Float64(exact) >= eigmin(Symmetric(H))
    end
end
