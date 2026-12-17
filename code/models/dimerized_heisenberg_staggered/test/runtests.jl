# Fast unit and regression tests for the dimerized spin-1/2 Heisenberg chain in a staggered field.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/dimerized_heisenberg_staggered/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "DimerizedHeisenbergStaggered.jl"))
using .DimerizedHeisenbergStaggered
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

@testset "Dimerized spin-1/2 Heisenberg chain in a staggered field" begin
    @testset "Exact frame equivalence and reflected reflection positivity" begin
        @test FRAME' * FRAME == Matrix{Q}(I, 4, 4)
        @test SWAP == transpose(SWAP)
        @test SWAP * SWAP == Matrix{Q}(I, 4, 4)
        @test SWAP * ROT_Z * SWAP == ROT_Z
        for (δ, h) in ((1 // 10, 1 // 4), (1 // 5, 1 // 10), (1 // 2, 1 // 2))
            @test frame_identity(δ, h)
            m = rotated_model(δ, h)
            @test isreal_model(m)
            @test verify_rp(m, rotated_rp(m, δ))
        end
    end

    @testset "Rotated and physical spectra match on L = 2, 4 cells" begin
        for (δ, h) in ((1 // 10, 1 // 4), (1 // 5, 1 // 10), (1 // 2, 1 // 2))
            mp = physical_model(δ, h)
            mr = rotated_model(δ, h)
            for L in (2, 4)
                sp = verified_ring_spectrum(mp, L)
                sr = verified_ring_spectrum(mr, L)
                @test sum(b.multiplicity * length(b.centers) for b in sr) == 4^L
                vp = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
                vr = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sr)...))
                @test maximum(abs.(vp .- vr)) < 1e-11
            end
        end
    end

    @testset "Block dimensions sum to 4^L" begin
        m = rotated_model(1 // 5, 1 // 10)
        for L in (2, 4, 6)
            tot = 0
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
            end
            @test tot == 4^L
        end
    end
end
