# Unit and regression tests for the 3-state quantum Potts chain.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia code/models/potts3/test/runtests.jl
include(joinpath(@__DIR__, "..", "src", "Potts3.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .Potts3, .RitzSeeds
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure,
    log_partition_enclosure
using CertifiedGaps.RitzBounds: partial_ring_spectrum
using CertifiedGaps.GapCertificates: coupled_seed_bounds, seed_defects
using LinearAlgebra, Test

BLAS.set_num_threads(1)

# Independent dense physical-basis Hamiltonian on L sites for cross-checking core blocks.
function full_potts3_hamiltonian(g::Real, L::Int)
    dim = 3^L
    H = zeros(Float64, dim, dim)
    pow3 = [3^k for k in 0:(L-1)]
    for s in 0:(dim-1)
        # Diagonal bond terms: -∑ (3 δ_{σ_j, σ_{j+1}} - 1)
        diag_e = 0.0
        for j in 0:(L-1)
            a = (s ÷ pow3[j+1]) % 3
            b = (s ÷ pow3[(j+1)%L+1]) % 3
            diag_e += a == b ? -2.0 : 1.0
        end
        H[s+1, s+1] += diag_e
        # Off-diagonal on-site terms: -g (X + X†)
        for j in 0:(L-1)
            a = (s ÷ pow3[j+1]) % 3
            base = s - a * pow3[j+1]
            for a2 in 0:2
                a2 == a && continue
                H[base + a2 * pow3[j+1] + 1, s+1] += -Float64(g)
            end
        end
    end
    return H
end

# Independent complex clock-operator matrix check of the bond and on-site definitions.
function clock_matrices()
    ω = cis(2π / 3)
    Z = Diagonal([1.0 + 0im, ω, ω^2]) |> Matrix
    X = ComplexF64[0 0 1; 1 0 0; 0 1 0]
    return Z, X
end

@testset "3-state quantum Potts chain" begin
    @testset "Clock-operator identity and exact reflection positivity" begin
        Z, X = clock_matrices()
        h_clock = -(kron(Z, conj(Z)) + kron(conj(Z), Z))
        @test maximum(abs, h_clock - Float64.(potts3_bond())) < 1e-14
        for g in (1//1, 2//1, 7//4, 13//8)
            o_clock = -Float64(g) * (X + X')
            @test maximum(abs, o_clock - Float64.(potts3_onsite(g))) < 1e-14
            m = potts3(g)
            @test isreal_model(m)
            rp = potts3_rp(m)
            @test verify_rp(m, rp)
            @test rp.weights == Rational{BigInt}[2, 6]
            @test length(rp.factors) == 2
            @test rp.reflection === nothing
        end
    end

    @testset "Core verified blocks vs independent full Hamiltonian" begin
        for g in (2//1, 7//4), L in (2, 4)
            m = potts3(g)
            spec = verified_ring_spectrum(m, L)
            @test sum(b -> b.multiplicity * length(b.centers), spec) == 3^L
            vals_core = sort(vcat([repeat(b.centers, b.multiplicity) for b in spec]...))
            vals_full = eigvals(Symmetric(full_potts3_hamiltonian(Float64(g), L)))
            @test maximum(abs, vals_core - vals_full) < 1e-12
            max_rad = maximum(b -> Float64(b.radius), spec)
            @test max_rad < 1e-11
        end
    end

    @testset "Ritz upper bounds and coupled defects on small ring (n0 = 4, 2n0 = 8)" begin
        g = 2//1
        m = potts3(g)
        s4 = verified_ring_spectrum(m, 4)
        s8 = verified_ring_spectrum(m, 8)
        p8 = partial_ring_spectrum(m, 8; howmany = _ -> 6, dense_max = 1000, tol = 1e-10)
        # Every Ritz upper bound must lie at or above the true eigenvalue of its block.
        for (pb, sb) in zip(p8, s8)
            @test pb.multiplicity == sb.multiplicity
            k = length(pb.upper)
            for i in 1:k
                @test Float64(pb.upper[i]) >= sb.centers[i] - Float64(sb.radius) - 1e-15
            end
        end
        # Coupled defects must bound the direct defects from above (valid weakening).
        β0 = 3 // 2
        direct = seed_defects(log_partition_enclosure(s4, β0),
            log_partition_enclosure(s8, β0), log_partition_enclosure(s8, 2β0))
        coupled = coupled_seed_bounds(m, 4, β0; small = s4, large = p8)
        @test coupled.eps_s >= direct.eps_s
        @test coupled.eps_t >= direct.eps_t
    end

    @testset "Finite bridge and tampering rejection" begin
        g = 2//1
        br = finite_bridge(g)
        @test [b["L"] for b in br] == [2, 4]
        for b in br
            lo = parse(Rational{BigInt}, b["gap_lower"])
            hi = parse(Rational{BigInt}, b["gap_upper"])
            @test 0 < lo <= hi
        end
        # Shifting partial upper bounds upward must strictly increase both coupled defects.
        m = potts3(g)
        s4 = verified_ring_spectrum(m, 4)
        p8 = partial_ring_spectrum(m, 8; howmany = _ -> 4, dense_max = 1000, tol = 1e-10)
        c1 = coupled_seed_bounds(m, 4, 3//2; small = s4, large = p8)
        p8_shifted = [typeof(b)(b.upper .+ 0.01, b.multiplicity, b.label) for b in p8]
        c2 = coupled_seed_bounds(m, 4, 3//2; small = s4, large = p8_shifted)
        @test c2.eps_s > c1.eps_s
        @test c2.eps_t > c1.eps_t
    end
end
