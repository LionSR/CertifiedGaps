using Test, LinearAlgebra
using CertifiedGaps, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra

include(joinpath(@__DIR__, "..", "src", "XXZLadder.jl"))
using .XXZLadder

@testset "Two-leg spin-1/2 XXZ ladder" begin
    @testset "Exact frame change and reflected RP" begin
        for Δ in (0 // 1, 1 // 2, 1 // 1, 2 // 1, 3 // 1), J in (1 // 1, 4 // 1)
            @test XXZLadder.check_frame(Δ, J)
            m = XXZLadder.ladder_model(Δ, J)
            rp = XXZLadder.ladder_rp(m, Δ)
            @test verify_rp(m, rp)
        end
        @test_throws ArgumentError XXZLadder.ladder_rp(
            XXZLadder.ladder_model(1 // 1, 2 // 1), -1 // 2)
    end

    @testset "Physical vs rotated spectrum match at L = 2, 4" begin
        for (Δ, J) in ((0 // 1, 5 // 1), (1 // 2, 4 // 1), (2 // 1, 5 // 1), (3 // 1, 6 // 1))
            mp = XXZLadder.physical_model(Δ, J)
            mr = XXZLadder.ladder_model(Δ, J)
            for L in (2, 4)
                ep = sort(float_ring_spectrum(mp, L).E)
                er = sort(float_ring_spectrum(mr, L).E)
                @test length(ep) == 4^L
                @test length(er) == 4^L
                @test maximum(abs.(ep .- er)) < 1e-11
            end
        end
    end

    @testset "Strong-rung asymptotic gap at large Jperp" begin
        # First-order perturbation in leg coupling:
        # for Delta < 1 the S^z = +-1 magnon band min is (1 + Delta)/2 * Jperp - 1;
        # for Delta > 1 the S^z = 0 triplet band min is Jperp - Delta.
        for (Δ, J, target) in (
            (0 // 1, 100 // 1, 49.0),
            (1 // 2, 100 // 1, 74.0),
            (2 // 1, 100 // 1, 98.0),
            (3 // 1, 100 // 1, 97.0),
        )
            m = XXZLadder.ladder_model(Δ, J)
            E = sort(float_ring_spectrum(m, 4).E)
            gap4 = E[2] - E[1]
            @test abs(gap4 - target) < 0.2
        end
    end

    @testset "Verified L = 4 spectrum dimensions sum to 4^4" begin
        m = XXZLadder.ladder_model(2 // 1, 5 // 1)
        blocks = verified_ring_spectrum(m, 4)
        s = spectrum_summary(blocks)
        @test s["dimension"] == 4^4
        @test s["max_radius_decimal"] < 1e-10
    end
end
