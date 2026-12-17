using Test, LinearAlgebra
using CertifiedGaps, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra

include(joinpath(@__DIR__, "..", "src", "TwoLegTFIMLongitudinal.jl"))
using .TwoLegTFIMLongitudinal

@testset "Two-leg Ising ladder in transverse and longitudinal fields" begin
    @testset "Exact reflection positivity in physical Z basis" begin
        for g in (0 // 1, 1 // 2, 3 // 2, 3 // 1), h in (0 // 1, 1 // 8, 1 // 2, 1 // 1)
            m = TwoLegTFIMLongitudinal.ladder_model(g, h)
            rp = TwoLegTFIMLongitudinal.ladder_rp(m)
            @test verify_rp(m, rp)
        end
    end

    @testset "Classical ferromagnetic limit (g = 0, h > 0)" begin
        # On L = 4 rungs (8 spins), flipping 1 spin costs 6 + 2h while flipping all 8 costs 16h.
        for h in (1 // 4, 1 // 2, 1 // 1)
            m = TwoLegTFIMLongitudinal.ladder_model(0 // 1, h)
            E = sort(float_ring_spectrum(m, 4).E)
            expected = min(6.0 + 2.0 * Float64(h), 16.0 * Float64(h))
            @test abs((E[2] - E[1]) - expected) < 1e-11
        end
    end

    @testset "Paramagnetic limit (large g, h = 0)" begin
        m = TwoLegTFIMLongitudinal.ladder_model(50 // 1, 0 // 1)
        E = sort(float_ring_spectrum(m, 4).E)
        # Single-spin flip at large g costs ~2g; leg+rung couplings shift band min by ~3.
        @test abs((E[2] - E[1]) - 97.0) < 0.5
    end

    @testset "Symmetry-blocked vs raw L = 3 spectrum match" begin
        m_sym = TwoLegTFIMLongitudinal.ladder_model(3 // 2, 1 // 2)
        m_raw = RingModel(4, m_sym.bond, m_sym.onsite; name = "raw")
        es = sort(float_ring_spectrum(m_sym, 3).E)
        er = sort(float_ring_spectrum(m_raw, 3).E)
        @test length(es) == 4^3
        @test maximum(abs.(es .- er)) < 1e-11
    end

    @testset "Verified L = 4 spectrum dimensions sum to 4^4" begin
        m = TwoLegTFIMLongitudinal.ladder_model(1 // 1, 1 // 2)
        blocks = verified_ring_spectrum(m, 4)
        s = spectrum_summary(blocks)
        @test s["dimension"] == 4^4
        @test s["max_radius_decimal"] < 1e-10
    end
end
