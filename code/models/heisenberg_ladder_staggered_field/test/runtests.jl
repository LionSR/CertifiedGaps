using Test, LinearAlgebra
using CertifiedGaps, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra

include(joinpath(@__DIR__, "..", "src", "HeisenbergLadderStaggeredField.jl"))
using .HeisenbergLadderStaggeredField

function physical_dense_hamiltonian(J::Float64, h::Float64, L::Int)
    Sx = [0.0 0.5; 0.5 0.0]
    Sy = [0.0 -0.5im; 0.5im 0.0]
    Sz = [0.5 0.0; 0.0 -0.5]
    I2 = Matrix{ComplexF64}(I, 2, 2)
    exch = kron(Sx, Sx) + kron(Sy, Sy) + kron(Sz, Sz)
    dim = 4^L
    H = zeros(ComplexF64, dim, dim)
    function embed_site(op, site)
        M = Matrix{ComplexF64}(I, 1, 1)
        for j in 0:(L-1)
            M = kron(M, j == site ? op : Matrix{ComplexF64}(I, 4, 4))
        end
        return M
    end
    function embed_leg(op, j1, j2, leg)
        S1 = leg == 1 ? kron(op, I2) : kron(I2, op)
        M = Matrix{ComplexF64}(I, 1, 1)
        for j in 0:(L-1)
            M = kron(M, (j == j1 || j == j2) ? S1 : Matrix{ComplexF64}(I, 4, 4))
        end
        return M
    end
    sz_diff = kron(Sz, I2) - kron(I2, Sz)
    for j in 0:(L-1)
        jn = (j + 1) % L
        H .+= embed_site(J * exch + ((-1)^j * h) * sz_diff, j)
        for leg in (1, 2), op in (Sx, Sy, Sz)
            H .+= embed_leg(op, j, jn, leg)
        end
    end
    return Hermitian(H)
end

@testset "Two-leg spin-1/2 Heisenberg ladder in a staggered field" begin
    @testset "Exact reflection positivity" begin
        for J in (1 // 2, 1 // 1, 2 // 1), h in (0 // 1, 3 // 4, 2 // 1)
            m = HeisenbergLadderStaggeredField.rotated_model(J, h)
            rp = HeisenbergLadderStaggeredField.ladder_rp(m)
            @test verify_rp(m, rp)
        end
    end

    @testset "Physical vs rotated spectrum match at L = 2, 4" begin
        for (J, h) in ((1 // 2, 2 // 1), (1 // 1, 1 // 1), (2 // 1, 3 // 2))
            mr = HeisenbergLadderStaggeredField.rotated_model(J, h)
            for L in (2, 4)
                ep = sort(real.(eigvals(physical_dense_hamiltonian(Float64(J), Float64(h), L))))
                er = sort(float_ring_spectrum(mr, L).E)
                @test length(ep) == 4^L
                @test maximum(abs.(ep .- er)) < 1e-11
            end
        end
    end

    @testset "Large-h Neel asymptotic gap" begin
        # Flipping one spin in the checkerboard Neel state costs h + (2 + Jperp) / 2.
        for (J, target) in ((1 // 2, 101.25), (1 // 1, 101.5), (2 // 1, 102.0))
            m = HeisenbergLadderStaggeredField.rotated_model(J, 100 // 1)
            E = sort(float_ring_spectrum(m, 4).E)
            @test abs((E[2] - E[1]) - target) < 0.1
        end
    end

    @testset "Verified L = 4 spectrum dimensions sum to 4^4" begin
        m = HeisenbergLadderStaggeredField.rotated_model(1 // 1, 2 // 1)
        blocks = verified_ring_spectrum(m, 4)
        s = spectrum_summary(blocks)
        @test s["dimension"] == 4^4
        @test s["max_radius_decimal"] < 1e-10
    end
end
