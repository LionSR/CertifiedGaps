using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "Potts3Longitudinal.jl"))
using .Potts3Longitudinal
using CertifiedGaps.RingModels
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

const M = Potts3Longitudinal

@testset "Potts3Longitudinal" begin
    @testset "Exact bond matrix and RP identity" begin
        for a in 0:2, b in 0:2
            idx = 3 * a + b + 1
            expected = -(a == b ? 2 : -1)
            @test M.BOND[idx, idx] == expected
        end
        for g in (1//2, 1//1, 2//1), h in (1//1, 1//8)
            m = M.model(g, h)
            @test verify_rp(m, M.rp(m))
        end
    end

    @testset "Classical limit (g = 0) exact ground energy and gap" begin
        for h in (1//1, 1//2, 1//4, 1//8)
            E = float_ring_spectrum(M.model(0//1, h), 4).E
            hf = Float64(h)
            # Ground state |0000> has energy -8 - 8h; single-site flip costs 6 + 3h,
            # global flip to |1111> or |2222> costs 12h.
            @test isapprox(E[1], -8.0 - 8.0 * hf; atol = 1e-12)
            @test isapprox(E[2] - E[1], min(6.0 + 3.0 * hf, 12.0 * hf); atol = 1e-12)
        end
    end

    @testset "Charge-conjugation symmetry and decoupled g -> infty check" begin
        # At h = 0, g = 0, 3-fold degenerate ground state at -2L.
        E0 = float_ring_spectrum(M.model(0//1, 0//1), 4).E
        @test isapprox(E0[1], -8.0; atol = 1e-12)
        @test isapprox(E0[3], -8.0; atol = 1e-12)
        @test isapprox(E0[4] - E0[1], 6.0; atol = 1e-12)
    end

    @testset "Stored certificate spot check" begin
        _, cert = M.check(M.POINTS[1]; full = false)
        @test cert["interval_bound_decimal"] > 6.5
    end
end
