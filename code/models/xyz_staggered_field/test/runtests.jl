# Unit and regression tests for spin-1/2 XYZ chain in a staggered field.
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "XYZStaggeredField.jl"))
using .XYZStaggeredField
using CertifiedGaps.RingModels: verify_rp
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum
using CertifiedGaps.GapCertificates: check_point
using CertifiedGaps.Results: read_result

BLAS.set_num_threads(1)
const ROOT = dirname(@__DIR__)

@testset "Spin-1/2 XYZ chain in a staggered field" begin
    @testset "Sublattice rotation and exact RP" begin
        @test U' * U == I2
        @test U' * X * U == -X
        @test U' * J * U == J
        @test U' * Z * U == -Z
        for (Jx, Jy, Jz, h) in [(1//1, 1//2, 0//1, 1//2), (1//1, 1//2, 2//1, 1//8)]
            pb = physical_bond(Jx, Jy, Jz)
            rb = rotated_bond(Jx, Jy, Jz)
            @test kron(U, I2)' * pb * kron(U, I2) == rb
            @test kron(I2, U)' * pb * kron(I2, U) == rb
            m = site_model(Jx, Jy, Jz, h)
            rp = site_rp(m, Jx, Jy, Jz)
            @test verify_rp(m, rp)
        end
    end

    @testset "Physical vs rotated 4- and 6-site spectra" begin
        for L in (4, 6)
            Jx, Jy, Jz, h = 1//1, 1//2, 2//1, 1//4
            Hphys = Float64.(physical_ring_matrix(Jx, Jy, Jz, h, L))
            Erot = sort!(float_ring_spectrum(site_model(Jx, Jy, Jz, h), L).E)
            @test maximum(abs.(eigvals(Symmetric(Hphys)) .- Erot)) < 1e-12
        end
    end

    @testset "Stored certificates replay cleanly" begin
        for p in POINTS
            m = site_model(p.Jx, p.Jy, p.Jz, p.h)
            path = point_path(ROOT, p.Jx, p.Jy, p.Jz, p.h)
            @test isfile(path)
            fresh = check_point(path, m; n0 = p.n0, β0 = p.β0,
                params = (; Jx = p.Jx, Jy = p.Jy, Jz = p.Jz, h = p.h),
                model_dir = ROOT, sources = SOURCES, rp = site_rp(m, p.Jx, p.Jy, p.Jz),
                spectra = false)
            stored = read_result(path, Dict{String,Any})
            @test fresh["gap_lower_bound"] == stored["gap_lower_bound"]
            @test fresh["interval_bound_decimal"] == stored["interval_bound_decimal"]
        end
    end
end
