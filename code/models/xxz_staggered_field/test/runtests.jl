# Unit and regression tests for the spin-1/2 XXZ chain in a staggered field.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/xxz_staggered_field/test/runtests.jl
include(joinpath(@__DIR__, "..", "src", "XXZStaggered.jl"))
using .XXZStaggered
using CertifiedGaps.RingModels: cell_model, is_frame_change, verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using LinearAlgebra, Test

BLAS.set_num_threads(1)

# Independent dense physical-basis XXZ Hamiltonian on an even ring of L spin-1/2 sites.
function full_physical_xxz(Δ::Real, h::Real, L::Int)
    dim = 1 << L
    H = zeros(Float64, dim, dim)
    sz(bit) = bit == 0 ? 0.5 : -0.5
    for s in 0:(dim-1)
        diag_e = 0.0
        for j in 0:(L-1)
            b1 = (s >> j) & 1
            b2 = (s >> ((j + 1) % L)) & 1
            diag_e += Float64(Δ) * sz(b1) * sz(b2)
            # j is 0-based: j=0 is site 1 (odd: +h S^z), j=1 is site 2 (even: -h S^z)
            diag_e += -Float64(h) * (iseven(j) ? -1.0 : 1.0) * sz(b1)
            if b1 != b2
                s2 = s ⊻ (1 << j) ⊻ (1 << ((j + 1) % L))
                H[s2+1, s+1] += 0.5
            end
        end
        H[s+1, s+1] += diag_e
    end
    return H
end

@testset "Spin-1/2 XXZ chain in a staggered field" begin
    @testset "Sublattice rotation identity and exact reflection positivity" begin
        @test U_ODD * X * U_ODD' == -X
        @test U_ODD * J * U_ODD' == J
        @test U_ODD * Z * U_ODD' == -Z
        @test U_ODD * U_ODD' == I2
        Ucell = kron(U_ODD, I2)
        for Δ in (1//2, 2//1, 3//1), h in (1//1, 1//2, 1//8)
            m = site_model(Δ, h)
            @test isreal_model(m)
            rp = site_rp(m, Δ)
            @test verify_rp(m, rp)
            @test rp.weights == Rational{BigInt}[1, 1, Δ]
            @test length(rp.factors) == 3
            @test rp.reflection === nothing
            mc = cell_model(m, BLOCKING.cell; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
            mp = physical_cell_model(Δ, h)
            @test is_frame_change(mp, mc, Ucell)
        end
    end

    @testset "Blocked verified spectra vs independent physical full Hamiltonian" begin
        for (Δ, h) in ((1//2, 1//2), (2//1, 1//4), (3//1, 1//8)), L in (4, 6)
            m = site_model(Δ, h)
            mc = cell_model(m, BLOCKING.cell; charge = BLOCKING.charge, modulus = BLOCKING.modulus)
            spec = verified_ring_spectrum(mc, L ÷ 2)
            @test sum(b -> b.multiplicity * length(b.centers), spec) == 2^L
            vals_core = sort(vcat([repeat(b.centers, b.multiplicity) for b in spec]...))
            vals_full = eigvals(Symmetric(full_physical_xxz(Float64(Δ), Float64(h), L)))
            @test maximum(abs, vals_core - vals_full) < 1e-12
            @test maximum(b -> Float64(b.radius), spec) < 1e-11
        end
    end

    @testset "Finite bridge at L = 4, 6" begin
        for (Δ, h) in ((1//2, 1//2), (2//1, 1//4), (3//1, 1//8))
            br = finite_bridge(Δ, h, [4, 6])
            @test [b["L"] for b in br] == [4, 6]
            for b in br
                lo = parse(Rational{BigInt}, b["gap_lower"])
                hi = parse(Rational{BigInt}, b["gap_upper"])
                @test 0 < lo <= hi
            end
        end
    end
end
