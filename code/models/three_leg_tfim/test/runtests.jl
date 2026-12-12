# Unit and regression tests for the three-leg transverse-field Ising ladder.
#     julia --project=code/julia code/models/three_leg_tfim/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "ThreeLegTFIM.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum, spectrum_summary

function dense_three_leg_tfim(L, g)
    # Independent 3L-spin Kronecker construction of the three-leg open-rung TFIM ladder.
    N = 3L
    Xf = Float64[0 1; 1 0]
    Zf = Float64[1 0; 0 -1]
    Id = Matrix{Float64}(I, 2, 2)
    idx(j, a) = 3 * (j - 1) + a
    dim = 2^N
    H = zeros(Float64, dim, dim)
    two_site(p, q, A) = begin
        op = ones(Float64, 1, 1)
        for s in 1:N
            op = kron(op, (s == p || s == q) ? A : Id)
        end
        op
    end
    one_site(p, A) = begin
        op = ones(Float64, 1, 1)
        for s in 1:N
            op = kron(op, s == p ? A : Id)
        end
        op
    end
    for j in 1:L
        jp = mod1(j + 1, L)
        for a in 1:3
            H .-= two_site(idx(j, a), idx(jp, a), Zf)
            H .-= Float64(g) * one_site(idx(j, a), Xf)
        end
        H .-= two_site(idx(j, 1), idx(j, 2), Zf)
        H .-= two_site(idx(j, 2), idx(j, 3), Zf)
    end
    return Symmetric(H)
end

@testset "Three-leg transverse-field Ising ladder" begin
    @testset "Exact reflection positivity and stoquasticity" begin
        for g in FIELDS
            m = ladder_model(g)
            @test isreal_model(m)
            @test verify_rp(m, ladder_rp(g))
            @test verify_rp(m, rp_certificate(m))
            # Off-diagonal entries of onsite term o are <= 0 for g >= 0 (stoquastic).
            O = real.(m.onsite)
            @test all(O[i, j] <= 0 for i in 1:8, j in 1:8 if i != j)
        end
    end

    @testset "Symmetry blocks match independent 3L-spin Hamiltonian" begin
        for g in (6 // 1, 21 // 4), L in (2, 3)
            E_dense = eigvals(dense_three_leg_tfim(L, g))
            E_blocks = float_ring_spectrum(ladder_model(g), L).E
            @test length(E_blocks) == 8^L
            @test maximum(abs.(E_dense .- E_blocks)) < 1e-12
            vspec = verified_ring_spectrum(ladder_model(g), L)
            @test spectrum_summary(vspec)["dimension"] == 8^L
        end
    end

    @testset "Positive transfer matrix T_M = Aᵀ A ⪰ 0 at M = 2" begin
        m = ladder_model(6 // 1)
        τ = 0.2
        W = Matrix{Float64}(I, 8, 8) - τ * Float64.(real.(m.onsite))
        @test all(W .>= 0)
        z = [[1.0, -1.0][((s >> k) & 1) + 1] for s in 0:7, k in 2:-1:0]
        # Bond factor matrix B_{s,s'} = ∏_{a=1}^3 (1 + τ z_{s,a} z_{s',a}) is PSD.
        B = [prod(1.0 + τ * z[i, a] * z[j, a] for a in 1:3) for i in 1:8, j in 1:8]
        @test minimum(eigvals(Symmetric(B))) > 0
        # 2-slice spatial transfer matrix T_2 (64×64) is symmetric PSD.
        w = [W[s1, s2] * W[s2, s1] for s1 in 1:8 for s2 in 1:8]
        K = kron(B, B)
        T2 = Diagonal(sqrt.(w)) * K * Diagonal(sqrt.(w))
        @test minimum(eigvals(Symmetric(T2))) >= -1e-12
    end

    @testset "Stored certificates (fast check)" begin
        if all(g -> isfile(certificate_path(g)), FIELDS)
            for g in FIELDS
                m = ladder_model(g)
                small = verified_ring_spectrum(m, N0)
                large = read_partial_spectrum(partial_spectrum_path(g))
                check_point(certificate_path(g), m; n0 = N0, β0 = SEED_MAP[g],
                    params = Dict("g" => g), model_dir = ROOT, rp = ladder_rp(g),
                    positive_transfer = POSITIVE_TRANSFER,
                    spectra = Dict(N0 => small, 2N0 => large))
            end
            summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
            @test summary["points"] ==
                  [certificate_row(read_result(certificate_path(g), Dict{String,Any}))
                   for g in FIELDS]
        end
    end
end
