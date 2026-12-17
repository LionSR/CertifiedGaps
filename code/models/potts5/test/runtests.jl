# Fast unit and regression tests for the 5-state quantum Potts chain.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts5/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "Potts5.jl"))
using .Potts5
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

@testset "5-state quantum Potts chain" begin
    @testset "Exact cyclotomic DFT equivalence and reflection positivity" begin
        @test R_FLIP == transpose(R_FLIP)
        @test R_FLIP * R_FLIP == ID5
        @test X_SHIFT^5 == ID5
        for g in (3 // 2, 2 // 1, 3 // 1, 4 // 1)
            @test dft_frame_identity(g)
            mp = physical_model(g)
            md = dual_model(g)
            @test isreal_model(mp)
            @test isreal_model(md)
            @test verify_rp(mp, physical_rp(mp))
            @test verify_rp(md, dual_rp(md))
        end
    end

    @testset "Physical and Z5-Fourier dual spectra match on L = 2, 3, 4" begin
        for g in (3 // 2, 2 // 1, 4 // 1)
            mp = physical_model(g)
            md = dual_model(g)
            for L in (2, 3, 4)
                sp = verified_ring_spectrum(mp, L)
                sd = verified_ring_spectrum(md, L)
                @test sum(b.multiplicity * length(b.centers) for b in sd) == 5^L
                vp = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
                vd = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sd)...))
                @test maximum(abs.(vp .- vd)) < 1e-11
            end
        end
    end

    @testset "Dual symmetry blocks are all real and sum to 5^L" begin
        m = dual_model(2 // 1)
        for L in (2, 4, 6)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 5^L
            @test all_real
        end
    end
end
