# Fast unit and regression tests for the spin-1 XXZ chain in a staggered field.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/spin1_xxz_staggered_field/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "SpinOneXXZStaggered.jl"))
using .SpinOneXXZStaggered
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum
using CertifiedGaps.RitzBounds: partial_ring_spectrum

BLAS.set_num_threads(1)

function dense_physical_hamiltonian(Δ, h, L)
    s2 = sqrt(2.0)
    sx = ComplexF64[0 1/s2 0; 1/s2 0 1/s2; 0 1/s2 0]
    sy = ComplexF64[0 -im/s2 0; im/s2 0 -im/s2; 0 im/s2 0]
    sz = ComplexF64[1 0 0; 0 0 0; 0 0 -1]
    hb = kron(sx, sx) + kron(sy, sy) + Float64(Δ) * kron(sz, sz)
    H = zeros(ComplexF64, 3^L, 3^L)
    for idx in 0:(L - 1)
        i = idx + 1
        j = (idx + 1) % L + 1
        sgn = iseven(idx) ? -1.0 : 1.0
        for bra in 0:(3^L - 1)
            digs = digits(bra, base = 3, pad = L)
            bi, bj = digs[L - i + 1], digs[L - j + 1]
            H[bra + 1, bra + 1] += sgn * Float64(h) * sz[bi + 1, bi + 1]
            for ki in 0:2, kj in 0:2
                val = hb[3bi + bj + 1, 3ki + kj + 1]
                iszero(val) && continue
                ket = bra + (ki - bi) * 3^(L - i) + (kj - bj) * 3^(L - j)
                H[bra + 1, ket + 1] += val
            end
        end
    end
    return Hermitian(H)
end

@testset "Spin-1 XXZ chain in a staggered field" begin
    @testset "Exact sublattice rotation and RP across Δ ≥ 0" begin
        @test ROT1 == transpose(ROT1)
        @test ROT1 * ROT1 == ID3
        @test ROT1 * XT * ROT1 == -XT
        @test ROT1 * AT * ROT1 == AT
        @test ROT1 * SZ * ROT1 == -SZ
        for (Δ, h) in ((0 // 1, 1 // 1), (1 // 2, 1 // 1), (2 // 1, 1 // 2), (3 // 1, 1 // 4))
            @test frame_identity(Δ, h)
            m = rotated_model(Δ, h)
            @test isreal_model(m)
            @test verify_rp(m, rotated_rp(m, Δ))
        end
    end

    @testset "Rotated verified spectrum matches independent physical S^z ED on L = 2, 4" begin
        for (Δ, h) in ((0 // 1, 1 // 1), (1 // 2, 3 // 2), (2 // 1, 1 // 2))
            m = rotated_model(Δ, h)
            for L in (2, 4)
                sp = verified_ring_spectrum(m, L)
                @test sum(b.multiplicity * length(b.centers) for b in sp) == 3^L
                vr = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
                vp = sort!(eigvals(dense_physical_hamiltonian(Δ, h, L)))
                @test maximum(abs.(vr .- vp)) < 1e-11
            end
        end
    end

    @testset "Ritz upper bounds hold on L = 6 against complete verified spectrum" begin
        m = rotated_model(2 // 1, 1 // 2)
        full6 = verified_ring_spectrum(m, 6)
        part6 = partial_ring_spectrum(m, 6; howmany = _ -> 4, dense_max = 10, tol = 1e-8)
        @test length(full6) == length(part6)
        for (fb, pb) in zip(full6, part6)
            @test fb.multiplicity == pb.multiplicity
            k = length(pb.upper)
            @test all(pb.upper[i] >= fb.centers[i] - fb.radius - 1e-12 for i in 1:k)
        end
    end

    @testset "All L = 6, 8, 10 blocks are real symmetric and sum to 3^L" begin
        m = rotated_model(1 // 2, 1 // 1)
        for L in (6, 8, 10)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 3^L
            @test all_real
        end
    end
end
