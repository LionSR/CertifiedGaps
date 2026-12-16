# Unit and regression tests for the quantum Ashkin-Teller chain.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/ashkin_teller/test/runtests.jl
include(joinpath(@__DIR__, "..", "src", "AshkinTeller.jl"))
using .AshkinTeller
using CertifiedGaps.RingModels: is_frame_change, verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using LinearAlgebra, Test

BLAS.set_num_threads(1)

# Independent dense physical-basis Hamiltonian on L two-qubit sites (dim 4^L).
function full_physical_hamiltonian(λ::Real, g::Real, L::Int)
    dim = 4^L
    H = zeros(Float64, dim, dim)
    pow4 = [4^k for k in 0:(L-1)]
    za(c) = c < 2 ? 1.0 : -1.0
    zb(c) = (c % 2 == 0) ? 1.0 : -1.0
    for s in 0:(dim-1)
        # Diagonal bond: -(Z_a Z_{a'} + Z_b Z_{b'} + λ Z_a Z_b Z_{a'} Z_{b'})
        diag_e = 0.0
        for j in 0:(L-1)
            c1 = (s ÷ pow4[j+1]) % 4
            c2 = (s ÷ pow4[(j+1)%L+1]) % 4
            diag_e -= za(c1) * za(c2) + zb(c1) * zb(c2) + λ * za(c1) * zb(c1) * za(c2) * zb(c2)
        end
        H[s+1, s+1] += diag_e
        # Off-diagonal on-site terms: -g (X_a + X_b + λ X_a X_b)
        for j in 0:(L-1)
            c = (s ÷ pow4[j+1]) % 4
            base = s - c * pow4[j+1]
            # X_a flips bit 1 (xor 2), X_b flips bit 0 (xor 1), X_a X_b flips both (xor 3)
            H[base + (c ⊻ 2) * pow4[j+1] + 1, s+1] += -Float64(g)
            H[base + (c ⊻ 1) * pow4[j+1] + 1, s+1] += -Float64(g)
            H[base + (c ⊻ 3) * pow4[j+1] + 1, s+1] += -Float64(g * λ)
        end
    end
    return H
end

# Independent 4-state Potts Kronecker-delta bond check for λ = 1.
function potts4_bond_check()
    B = zeros(Rational{BigInt}, 16, 16)
    for a in 0:3, b in 0:3
        idx = 4a + b + 1
        B[idx, idx] = -(a == b ? 3 : -1)
    end
    return B
end

@testset "Quantum Ashkin-Teller chain" begin
    @testset "Hadamard frame change, 4-state Potts identity, and exact RP" begin
        W = site_hadamard()
        @test W * W == Matrix{Rational{BigInt}}(I, 4, 4)
        @test W == transpose(W)
        # λ = 1 physical bond equals -(4 δ_{σ,σ'} - 1)
        mp1 = physical_ashkin_teller(1//1, 2//1)
        @test real.(mp1.bond) == potts4_bond_check()
        for λ in (1//4, 1//2, 1//1), g in (2//1, 3//1)
            mp = physical_ashkin_teller(λ, g)
            mr = ashkin_teller(λ, g)
            @test isreal_model(mp) && isreal_model(mr)
            @test is_frame_change(mp, mr, W)
            rp_r = ashkin_teller_rp(mr, λ)
            rp_p = physical_ashkin_teller_rp(mp, λ)
            @test verify_rp(mr, rp_r)
            @test verify_rp(mp, rp_p)
            @test rp_r.weights == Rational{BigInt}[1, 1, λ]
            @test length(rp_r.factors) == 3
            @test rp_r.reflection === nothing
        end
    end

    @testset "Core verified blocks vs independent physical full Hamiltonian" begin
        for (λ, g) in ((1//1, 2//1), (1//2, 5//2), (1//4, 3//1)), L in (2, 4)
            m = ashkin_teller(λ, g)
            spec = verified_ring_spectrum(m, L)
            @test sum(b -> b.multiplicity * length(b.centers), spec) == 4^L
            vals_core = sort(vcat([repeat(b.centers, b.multiplicity) for b in spec]...))
            vals_full = eigvals(Symmetric(full_physical_hamiltonian(Float64(λ), Float64(g), L)))
            @test maximum(abs, vals_core - vals_full) < 1e-12
            @test maximum(b -> Float64(b.radius), spec) < 1e-11
        end
    end

    @testset "Finite bridge at L = 2" begin
        for (λ, g) in ((1//1, 2//1), (1//2, 5//2), (1//4, 3//1))
            br = finite_bridge(λ, g)
            @test [b["L"] for b in br] == [2]
            lo = parse(Rational{BigInt}, br[1]["gap_lower"])
            hi = parse(Rational{BigInt}, br[1]["gap_upper"])
            @test 0 < lo <= hi
        end
    end
end
