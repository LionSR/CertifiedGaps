using Test, LinearAlgebra
using CertifiedGaps, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra

include(joinpath(@__DIR__, "..", "src", "SpinOneXXZLargeD.jl"))
using .SpinOneXXZLargeD

@testset "Spin-1 XXZ chain with single-ion anisotropy" begin
    @testset "Exact Gaussian-integer Cartesian frame and reflected RP" begin
        frame = SpinOneXXZLargeD.cartesian_frame()
        @test frame.norms == [2, 1, 2]
        for Δ in (0 // 1, 1 // 2, 1 // 1, 2 // 1, 3 // 1), D in (0 // 1, 4 // 1)
            m = SpinOneXXZLargeD.ring_model(Δ, D)
            rp = SpinOneXXZLargeD.rp_data(m, Δ)
            @test verify_rp(m, rp)
        end
        @test_throws ArgumentError SpinOneXXZLargeD.rp_data(
            SpinOneXXZLargeD.ring_model(1 // 1, 4 // 1), -1 // 2)
    end

    @testset "Cartesian vs Sz-basis spectrum match at L = 4" begin
        ε(a, b, c) = (a - b) * (b - c) * (c - a) ÷ 2
        G = [Rational{BigInt}[ε(α, a, b) for a in 1:3, b in 1:3] for α in 1:3]
        Sz2 = Rational{BigInt}[1 0 0; 0 1 0; 0 0 0]
        for (Δ, D) in ((0 // 1, 5 // 1), (1 // 2, 4 // 1), (2 // 1, 5 // 1), (3 // 1, 6 // 1))
            h_cart = -(kron(G[1], G[1]) + kron(G[2], G[2]) + Δ * kron(G[3], G[3]))
            m_cart = RingModel(3, h_cart, D * Sz2; name = "Cartesian")
            m_sz = SpinOneXXZLargeD.ring_model(Δ, D)
            ec = sort(float_ring_spectrum(m_cart, 4).E)
            es = sort(float_ring_spectrum(m_sz, 4).E)
            @test length(ec) == 3^4
            @test maximum(abs.(ec .- es)) < 1e-11
        end
    end

    @testset "Large-D asymptotic single-magnon gap" begin
        # First-order dispersion in the large-D limit: E_1(k) = D + 2 cos(k), min D - 2.
        for Δ in (0 // 1, 1 // 2, 2 // 1, 3 // 1)
            m = SpinOneXXZLargeD.ring_model(Δ, 100 // 1)
            E = sort(float_ring_spectrum(m, 6).E)
            @test abs((E[2] - E[1]) - 98.0) < 0.1
        end
    end

    @testset "Verified L = 6 spectrum dimensions sum to 3^6" begin
        m = SpinOneXXZLargeD.ring_model(2 // 1, 5 // 1)
        blocks = verified_ring_spectrum(m, 6)
        s = spectrum_summary(blocks)
        @test s["dimension"] == 3^6
        @test s["max_radius_decimal"] < 1e-10
    end
end
