# Fast unit and regression tests for the dimerized spin-1 bilinear-biquadratic chain.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/blbq_dimerized/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "BLBQDimerized.jl"))
using .BLBQDimerized
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

function dense_sz_hamiltonian(λ, δ, L)
    # Standard S^z basis spin-1 matrices
    s2 = sqrt(2.0)
    sx = ComplexF64[0 1/s2 0; 1/s2 0 1/s2; 0 1/s2 0]
    sy = ComplexF64[0 -im/s2 0; im/s2 0 -im/s2; 0 im/s2 0]
    sz = ComplexF64[1 0 0; 0 0 0; 0 0 -1]
    id3 = Matrix{ComplexF64}(I, 3, 3)
    ss = kron(sx, sx) + kron(sy, sy) + kron(sz, sz)
    hb = ss - Float64(λ) * (ss * ss)
    N = 2L
    H = zeros(ComplexF64, 3^N, 3^N)
    # Embed two-site bond hb on sites (i, j) (1-based)
    for idx in 0:(N - 1)
        i = idx + 1
        j = (idx + 1) % N + 1
        c = isodd(i) ? (1.0 + Float64(δ)) : (1.0 - Float64(δ))
        # Direct matrix elements
        for bra in 0:(3^N - 1)
            digs = digits(bra, base = 3, pad = N)
            # Note big-endian site ordering matches kron
            bi, bj = digs[N - i + 1], digs[N - j + 1]
            for ki in 0:2, kj in 0:2
                val = hb[3bi + bj + 1, 3ki + kj + 1]
                iszero(val) && continue
                ket = bra + (ki - bi) * 3^(N - i) + (kj - bj) * 3^(N - j)
                H[bra + 1, ket + 1] += c * val
            end
        end
    end
    return Hermitian(H)
end

@testset "Dimerized spin-1 BLBQ chain" begin
    @testset "Exact 10-factor reflected RP and algebraic identities" begin
        @test SWAP9 == transpose(SWAP9)
        @test SWAP9 * SWAP9 == ID9
        @test PX_CELL == transpose(PX_CELL)
        @test PX_CELL * PX_CELL == ID9
        @test SWAP9 * PX_CELL == PX_CELL * SWAP9
        # Single-bond eigenvalues of S·S - λ(S·S)²:
        # S=0: -2 - 4λ (mult 1), S=1: -1 - λ (mult 3), S=2: 1 - λ (mult 5)
        for λ in (0 // 1, 1 // 4, 1 // 2, 1 // 1, 2 // 1)
            ev = sort!(eigvals(Symmetric(Float64.(single_bond(λ)))))
            expected = sort!(vcat(
                fill(-2.0 - 4.0 * Float64(λ), 1),
                fill(-1.0 - Float64(λ), 3),
                fill(1.0 - Float64(λ), 5),
            ))
            @test maximum(abs.(ev .- expected)) < 1e-12
        end
        for (λ, δ) in (
            (0 // 1, 4 // 5), (1 // 4, 4 // 5), (1 // 2, 3 // 4),
            (1 // 1, 3 // 5), (2 // 1, 1 // 2),
        )
            m = dimer_model(λ, δ)
            @test isreal_model(m)
            @test SWAP9 * m.onsite * SWAP9 == m.onsite
            @test verify_rp(m, dimer_rp(m, λ, δ))
        end
    end

    @testset "Blocked Cartesian spectrum matches independent S^z ED on L = 2 cells (4 spins)" begin
        for (λ, δ) in ((1 // 4, 4 // 5), (1 // 1, 3 // 5), (2 // 1, 1 // 2))
            m = dimer_model(λ, δ)
            sp = verified_ring_spectrum(m, 2)
            @test sum(b.multiplicity * length(b.centers) for b in sp) == 9^2
            vb = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
            vd = sort!(eigvals(dense_sz_hamiltonian(λ, δ, 2)))
            @test maximum(abs.(vb .- vd)) < 1e-11
        end
    end

    @testset "All L = 2, 3, 4 cell blocks are real symmetric and sum to 9^L" begin
        m = dimer_model(1 // 1, 3 // 5)
        for L in (2, 3, 4)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 9^L
            @test all_real
        end
    end
end
