# Fast unit and regression tests for the frustrated two-leg transverse-field Ising ladder.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_two_leg_tfim/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "FrustratedTwoLegTFIM.jl"))
using .FrustratedTwoLegTFIM
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

@testset "Frustrated two-leg TFIM ladder" begin
    @testset "Exact Hadamard frame equivalence and rank-2 RP" begin
        @test HAD4 == transpose(HAD4)
        @test HAD4 * HAD4 == ID4
        @test SWAP4 == transpose(SWAP4)
        @test SWAP4 * SWAP4 == ID4
        for (Jx, g) in (
            (-1 // 1, 3 // 1), (-1 // 2, 2 // 1), (-1 // 4, 3 // 1),
            (1 // 2, 4 // 1), (1 // 1, 5 // 1),
        )
            @test frame_identity(Jx, g)
            mp = physical_model(Jx, g)
            mh = hadamard_model(Jx, g)
            @test isreal_model(mp)
            @test isreal_model(mh)
            @test verify_rp(mp, physical_rp(mp, Jx))
            @test verify_rp(mh, hadamard_rp(mh, Jx))
        end
    end

    @testset "Physical and Hadamard spectra match on L = 2, 4 rungs" begin
        for (Jx, g) in ((-1 // 1, 3 // 1), (-1 // 2, 2 // 1), (1 // 2, 4 // 1))
            mp = physical_model(Jx, g)
            mh = hadamard_model(Jx, g)
            for L in (2, 4)
                sp = verified_ring_spectrum(mp, L)
                sh = verified_ring_spectrum(mh, L)
                @test sum(b.multiplicity * length(b.centers) for b in sh) == 4^L
                vp = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
                vh = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sh)...))
                @test maximum(abs.(vp .- vh)) < 1e-11
            end
        end
    end

    @testset "All blocks are real symmetric and sum to 4^L" begin
        m = hadamard_model(-1 // 2, 2 // 1)
        for L in (2, 4, 6)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 4^L
            @test all_real
        end
    end
end
