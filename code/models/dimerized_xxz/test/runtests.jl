# Unit and regression tests for the dimerized spin-1/2 XXZ chain.
#     julia --project=code/julia code/models/dimerized_xxz/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "DimerizedXXZ.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum, verified_ring_spectrum,
    spectrum_summary

function dense_physical_dimerized_xxz(L, Delta, delta)
    # Build H_L = Σ_{j=1}^{2L} [1 + (-1)^j δ] h_XXZ(Δ) directly in the physical S^z basis.
    N = 2L
    Sx, iSy, Sz = Float64.(SX), Float64.(J), Float64.(SZ)
    Id = Matrix{Float64}(I, 2, 2)
    dim = 2^N
    H = zeros(Float64, dim, dim)
    for j in 1:N
        jp = mod1(j + 1, N)
        # Intra-cell bonds (odd j: 1-2, 3-4, ...) carry 1 + δ; inter-cell (even j) carry 1 - δ.
        w = isodd(j) ? (1.0 + Float64(delta)) : (1.0 - Float64(delta))
        for (coeff, A) in ((w, Sx), (-w, iSy), (w * Float64(Delta), Sz))
            op = ones(Float64, 1, 1)
            for s in 1:N
                op = kron(op, (s == j || s == jp) ? A : Id)
            end
            H .+= coeff * op
        end
    end
    return Symmetric(H)
end

@testset "Dimerized spin-1/2 XXZ chain" begin
    @testset "Exact frame change and reflected RP" begin
        for p in POINTS
            pm, rm = physical_model(p), rotated_model(p)
            @test is_frame_change(pm, rm, U_CELL)
            @test isreal_model(rm)
            rp = rotated_rp(p)
            @test verify_rp(rm, rp)
            @test verify_rp(rm, rp_certificate(rm; reflection = CELL_SWAP))
        end
        @test_throws ArgumentError rotated_rp(-1 // 2, 1 // 2)
        @test_throws ArgumentError rotated_rp(1 // 2, 1 // 1)
    end

    @testset "Symmetry blocks match physical dense Hamiltonian" begin
        for (Δ, δ) in [(1 // 2, 1 // 2), (3 // 1, 3 // 5)], L in (2, 4)
            E_phys = eigvals(dense_physical_dimerized_xxz(L, Δ, δ))
            E_rot = float_ring_spectrum(rotated_model(Δ, δ), L).E
            @test length(E_rot) == 4^L
            @test maximum(abs.(E_phys .- E_rot)) < 1e-12
            vspec = verified_ring_spectrum(rotated_model(Δ, δ), L)
            @test spectrum_summary(vspec)["dimension"] == 4^L
        end
    end

    @testset "Free-fermion XX limit (Delta = 0) exact SSH gap" begin
        # In spin-1/2 normalization S^x S^x + S^y S^y = (1/2)(S^+ S^- + S^- S^+), Jordan-Wigner
        # gives free SSH fermions with dispersion ε(k) = (1/2)√((1+δ)² + (1-δ)² + 2(1-δ²)cos k)
        # and bulk single-particle gap ε(π) = δ = 1/2 at δ = 1/2.
        δ = 1 // 2
        m = rotated_model(0 // 1, δ)
        @test verify_rp(m, rotated_rp(0 // 1, δ))
        spec = float_ring_spectrum(m, 6)
        gap6 = spec.E[2] - spec.E[1]
        @test abs(gap6 - Float64(δ)) < 1e-3
    end

    @testset "Stored certificates (fast check)" begin
        if all(p -> isfile(certificate_path(p)), POINTS)
            for p in POINTS
                check_point(certificate_path(p), rotated_model(p); point(p)..., spectra = false)
            end
            summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
            @test summary["points"] ==
                  [certificate_row(read_result(certificate_path(p), Dict{String,Any}))
                   for p in POINTS]
        end
    end
end
