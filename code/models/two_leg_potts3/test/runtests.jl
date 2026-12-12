using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "TwoLegPotts3.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

@testset "TwoLegPotts3" begin
    @testset "Symmetries and exact RP identity" begin
        @test LEG_SWAP * LEG_SWAP == I9
        @test CHARGE_CONJ * CHARGE_CONJ == I9
        @test LEG_SWAP * CHARGE_CONJ == CHARGE_CONJ * LEG_SWAP
        for g in FIELDS
            m = potts_ladder_model(g)
            @test verify_rp(m, potts_ladder_rp(g))
        end
    end

    @testset "Nonnegativity of on-site Trotter matrix 1 - tau o" begin
        for g in (0//1, 17//4, 8//1)
            o = RUNG_Z - RationalBig(g) * RUNG_X
            for τ in (0//1, 1//4, 1//2)
                W = I9 - RationalBig(τ) * o
                @test all(W .>= 0)
            end
        end
    end

    @testset "Classical ferromagnetic limit (g = 0) exact ground energy and gap" begin
        # L = 2 rungs (4 sites, 6 Potts bonds total): ground state is 3-fold degenerate at -12;
        # flipping one entire leg breaks only the 2 rung bonds (cost 2 * 3 = 6 < single-spin 9).
        E0 = float_ring_spectrum(potts_ladder_model(0//1), 2).E
        @test isapprox(E0[1], -12.0; atol = 1e-12)
        @test isapprox(E0[3], -12.0; atol = 1e-12)
        @test isapprox(E0[4] - E0[1], 6.0; atol = 1e-12)
    end

    @testset "Symmetry-blocked vs unblocked spectrum match at L = 2 rungs" begin
        m_sym = potts_ladder_model(5//1)
        m_raw = RingModel(9, BOND, RUNG_Z - RationalBig(5//1) * RUNG_X)
        @test maximum(abs.(float_ring_spectrum(m_sym, 2).E .-
            float_ring_spectrum(m_raw, 2).E)) < 1e-12
    end

    @testset "Stored certificate spot check" begin
        g = FIELDS[1]
        cert = read_result(certificate_path(g), Dict{String,Any})
        @test cert["interval_bound_decimal"] > 7.0
    end
end
