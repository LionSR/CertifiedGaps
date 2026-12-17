# Fast unit and regression tests for the spin-1 BLBQ chain with single-ion anisotropy.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/blbq_largeD/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "SpinOneBLBQLargeD.jl"))
using .SpinOneBLBQLargeD
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

@testset "Spin-1 BLBQ chain with single-ion anisotropy" begin
    @testset "Exact 10-factor Cartesian RP and symmetries" begin
        @test SWAP_XY == transpose(SWAP_XY)
        @test SWAP_XY * SWAP_XY == ID3
        @test SWAP_XY * SZ2 * SWAP_XY == SZ2
        @test -GZ * GZ == SZ2
        for (lam, D) in ((0 // 1, 4 // 1), (1 // 4, 4 // 1), (1 // 2, 5 // 1),
                         (1 // 1, 6 // 1), (2 // 1, 10 // 1))
            m = blbq_largeD_model(lam, D)
            @test isreal_model(m)
            @test verify_rp(m, blbq_largeD_rp(m, lam))
        end
    end

    @testset "Cartesian spectrum matches independent S^z-basis Hamiltonian (L = 3, 4)" begin
        for (lam, D) in ((1 // 4, 4 // 1), (1 // 1, 6 // 1), (2 // 1, 10 // 1))
            m = blbq_largeD_model(lam, D)
            for L in (3, 4)
                spec = verified_ring_spectrum(m, L)
                @test sum(b.multiplicity * length(b.centers) for b in spec) == 3^L
                v_cart = sort!(vcat((repeat(b.centers, b.multiplicity) for b in spec)...))
                v_sz = eigvals(Symmetric(sz_basis_hamiltonian(lam, D, L)))
                @test maximum(abs.(v_cart .- v_sz)) < 1e-11
            end
        end
    end

    @testset "All blocks are real symmetric and sum to 3^L" begin
        m = blbq_largeD_model(1 // 1, 6 // 1)
        for L in (4, 6, 8)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 3^L
            @test all_real
        end
    end
end
