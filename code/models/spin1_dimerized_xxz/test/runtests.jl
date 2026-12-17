using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "SpinOneDimerizedXXZ.jl"))
using .SpinOneDimerizedXXZ
using CertifiedGaps.RingModels
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

const M = SpinOneDimerizedXXZ

@testset "SpinOneDimerizedXXZ" begin
    @testset "Exact frame equivalence and RP identity" begin
        for Δ in (0//1, 1//2, 3//2, 2//1, 5//2, 3//1)
            δ = 19//20
            p = M.physical(Δ, δ)
            r = M.model(Δ, δ)
            @test is_frame_change(p, r, M.cell_unitary())
            @test verify_rp(r, M.rp(r, Δ, δ))
        end
    end

    @testset "Physical vs rotated spectrum match at L = 2 cells (4 spins)" begin
        for (Δ, δ) in ((0//1, 9//10), (1//2, 17//20), (2//1, 9//10), (3//1, 19//20))
            ep = float_ring_spectrum(M.physical(Δ, δ), 2).E
            er = float_ring_spectrum(M.model(Δ, δ), 2).E
            @test maximum(abs.(ep .- er)) < 1e-12
        end
    end

    @testset "Isolated dimer limit (delta = 1) analytic ground energy and gap" begin
        for Δ in (0//1, 1//2, 3//2, 2//1, 5//2, 3//1)
            E = float_ring_spectrum(M.model(Δ, 1//1), 2).E
            d = Float64(Δ)
            # Each strong dimer has coupling 2: H_dimer = 2(S^x S^x + S^y S^y + Δ S^z S^z).
            e0_dimer = -(d + sqrt(d^2 + 8.0))
            e1_dimer = d <= 1.0 ? -2.0 : -2.0 * d
            @test isapprox(E[1], 2 * e0_dimer; atol = 1e-12)
            @test isapprox(E[2] - E[1], e1_dimer - e0_dimer; atol = 1e-12)
        end
    end

    @testset "Stored certificate spot check" begin
        _, cert = M.check(M.POINTS[1]; full = false)
        @test cert["interval_bound_decimal"] > 0.2
    end
end
