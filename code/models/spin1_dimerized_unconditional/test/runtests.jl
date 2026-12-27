using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "Spin1DimerizedUnconditional.jl"))
using .Spin1DimerizedUnconditional

@testset "Spin1DimerizedUnconditional" begin
    @testset "Exact RP and rotated S^z equivalence" begin
        rp = verify_cartesian_rp()
        @test rp.model.d == 9
        @test verify_rotated_sz_equivalence()
    end

    @testset "Integer matrix P_2 properties" begin
        P2 = build_P_dense(2)
        @test size(P2) == (81, 81)
        @test P2 == transpose(P2)
        @test all(>=(0), P2)
        # Exact row-sum bound p0 = 120
        @test maximum(sum(P2; dims = 2)) <= 120
        # Compare spectrum of (40I - P2)/10 against direct Cartesian RingModel spectrum
        rp = verify_cartesian_rp()
        H_stoq = (40.0 .* Matrix{Float64}(I, 81, 81) .- Float64.(P2)) ./ 10.0
        ev_stoq = sort(eigvals(Symmetric(H_stoq)))
        # Build 2-cell Cartesian Hamiltonian directly from rp.model
        I9 = Matrix{Float64}(I, 9, 9)
        h_bond = Float64.(rp.model.bond)
        o_site = Float64.(rp.model.onsite)
        # Swap two 9-dim cells for closing bond (2, 1)
        S2 = zeros(Float64, 81, 81)
        for a in 0:8, b in 0:8
            S2[b * 9 + a + 1, a * 9 + b + 1] = 1.0
        end
        H_cart = h_bond + S2 * h_bond * S2 + kron(o_site, I9) + kron(I9, o_site)
        ev_cart = sort(eigvals(Symmetric(H_cart)))
        @test maximum(abs.(ev_stoq .- ev_cart)) < 1e-12
    end

    @testset "Stored certificate verification" begin
        res = check_certificate(; full = true)
        @test Float64(res.interval_bound) > 0.207
        @test Float64(res.chain_bound) > 0.2069
    end
end
