# Fast unit and regression tests for the two-leg spin-1/2 XYZ ladder.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xyz_ladder/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "XYZLadder.jl"))
using .XYZLadder
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

@testset "Two-leg spin-1/2 XYZ ladder" begin
    @testset "Exact physical-basis reflected reflection positivity" begin
        @test F_RP == transpose(F_RP)
        @test F_RP * F_RP == ID4
        @test F_RP * RUNG_DOT * F_RP == RUNG_DOT
        for (Jz, Jp) in ((0 // 1, 2 // 1), (1 // 4, 7 // 4), (3 // 2, 5 // 2))
            m = xyz_ladder(Jz, Jp)
            @test isreal_model(m)
            @test verify_rp(m, xyz_ladder_rp(m, Jz))
        end
    end

    @testset "Blocks match independent physical Hamiltonian (L = 2, 4)" begin
        for (Jz, Jp) in ((0 // 1, 2 // 1), (1 // 4, 5 // 2), (3 // 2, 3 // 1))
            m = xyz_ladder(Jz, Jp)
            for L in (2, 4)
                spec = verified_ring_spectrum(m, L)
                @test sum(b.multiplicity * length(b.centers) for b in spec) == 4^L
                blk_vals = Float64[]
                for b in spec
                    for _ in 1:b.multiplicity
                        append!(blk_vals, b.centers)
                    end
                end
                sort!(blk_vals)
                phys_vals = eigvals(Symmetric(physical_hamiltonian(Jz, Jp, L)))
                @test maximum(abs.(blk_vals .- phys_vals)) < 1e-11
            end
        end
    end

    @testset "All blocks are real symmetric and sum to 4^L" begin
        m = xyz_ladder(1 // 4, 2 // 1)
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
