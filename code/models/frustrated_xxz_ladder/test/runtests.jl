# Fast unit and regression tests for the frustrated two-leg spin-1/2 XXZ ladder.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/frustrated_xxz_ladder/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "FrustratedXXZLadder.jl"))
using .FrustratedXXZLadder
using CertifiedGaps.RingModels: verify_rp, isreal_model
using CertifiedGaps.VerifiedSpectra: ring_blocks, verified_ring_spectrum

BLAS.set_num_threads(1)

function dense_ring_hamiltonian(Jx, Δ, Jp, L)
    sx = Float64[0 0.5; 0.5 0]
    sy = ComplexF64[0 -0.5im; 0.5im 0]
    sz = Float64[0.5 0; 0 -0.5]
    id2 = Matrix{ComplexF64}(I, 2, 2)
    N = 2L
    H = zeros(ComplexF64, 2^N, 2^N)
    function add_pair!(i, j, c)
        for (op, w) in ((sx, 1.0), (sy, 1.0), (sz, Float64(Δ)))
            term = Matrix{ComplexF64}(I, 1, 1)
            for s in 1:N
                term = kron(term, (s == i || s == j) ? op : id2)
            end
            H .+= c * w .* term
        end
    end
    for r in 0:(L - 1)
        rn = (r + 1) % L
        a, b = 2r + 1, 2r + 2
        an, bn = 2rn + 1, 2rn + 2
        add_pair!(a, b, Float64(Jp))
        add_pair!(a, an, 1.0)
        add_pair!(b, bn, 1.0)
        add_pair!(a, bn, Float64(Jx))
        add_pair!(b, an, Float64(Jx))
    end
    return Hermitian(H)
end

@testset "Frustrated two-leg XXZ ladder" begin
    @testset "Exact cell reflection and reflected RP across |Jx| ≤ 1, Δ ≥ 0" begin
        @test F_REFL == transpose(F_REFL)
        @test F_REFL * F_REFL == ID4
        @test SWAP4 == transpose(SWAP4)
        @test SWAP4 * SWAP4 == ID4
        @test FLIP4 == transpose(FLIP4)
        @test FLIP4 * FLIP4 == ID4
        for (Jx, Δ, Jp) in (
            (1 // 2, 0 // 1, 2 // 1),
            (1 // 2, 1 // 2, 5 // 2),
            (1 // 2, 2 // 1, 3 // 1),
            (1 // 1, 0 // 1, 2 // 1),
            (1 // 1, 3 // 1, 3 // 1),
            (-1 // 1, 1 // 2, 3 // 1),
        )
            m = ladder_model(Jx, Δ, Jp)
            @test isreal_model(m)
            @test F_REFL * m.onsite * F_REFL == m.onsite
            @test verify_rp(m, ladder_rp(m, Jx, Δ))
        end
    end

    @testset "Blocked verified spectrum matches independent dense spin-1/2 ED" begin
        for (Jx, Δ, Jp) in ((1 // 2, 0 // 1, 2 // 1), (1 // 2, 2 // 1, 5 // 2),
                            (1 // 1, 1 // 2, 2 // 1))
            m = ladder_model(Jx, Δ, Jp)
            for L in (2, 4)
                sp = verified_ring_spectrum(m, L)
                @test sum(b.multiplicity * length(b.centers) for b in sp) == 4^L
                vb = sort!(vcat((repeat(b.centers, b.multiplicity) for b in sp)...))
                vd = sort!(eigvals(dense_ring_hamiltonian(Jx, Δ, Jp, L)))
                @test maximum(abs.(vb .- vd)) < 1e-11
            end
        end
    end

    @testset "All blocks are real symmetric and sum to 4^L" begin
        m = ladder_model(1 // 2, 2 // 1, 5 // 2)
        for L in (2, 4, 6)
            tot = 0
            all_real = true
            ring_blocks(m, L; exact = false, sparse = true) do M, _, mult, _
                tot += size(M, 1) * mult
                all_real &= (eltype(M) <: Real)
            end
            @test tot == 4^L
            @test all_real
        end
    end
end
