# Unit and regression tests for the spin-1 Heisenberg chain in a staggered field.
#     julia --project=code/julia code/models/spin1_staggered_field/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "SpinOneStaggeredField.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum, spectrum_summary

function dense_physical_spin1_staggered(L, h)
    # Build H_L = Σ_j S_j·S_{j+1} - h Σ_j (-1)^j S_j^z directly in the physical S^z basis.
    Sx = Float64.(X1) / sqrt(2.0)
    iSy = Float64.(A1) / sqrt(2.0)
    Sz = Float64.(Z1)
    Id = Matrix{Float64}(I, 3, 3)
    dim = 3^L
    H = zeros(Float64, dim, dim)
    for j in 1:L
        sign = isodd(j) ? -1.0 : 1.0    # (-1)^j; even rings are shift-invariant up to spin flip
        op = ones(Float64, 1, 1)
        for s in 1:L
            op = kron(op, s == j ? (-Float64(h) * sign * Sz) : Id)
        end
        H .+= op
    end
    for j in 1:L
        jp = mod1(j + 1, L)
        for (coeff, A) in ((1.0, Sx), (-1.0, iSy), (1.0, Sz))
            op = ones(Float64, 1, 1)
            for s in 1:L
                op = kron(op, (s == j || s == jp) ? A : Id)
            end
            H .+= coeff * op
        end
    end
    return Symmetric(H)
end

@testset "Spin-1 Heisenberg chain in a staggered field" begin
    @testset "Exact sublattice rotation and reflection positivity" begin
        @test verify_sublattice_rotation()
        for h in FIELDS
            m = site_model(h)
            rp = site_rp(h)
            @test isreal_model(m)
            @test verify_rp(m, rp)
            @test verify_rp(m, rp_certificate(m))
        end
    end

    @testset "Rotated RingModel matches physical staggered-field Hamiltonian" begin
        for h in (1 // 1, 3 // 2), L in (4, 6)
            E_phys = eigvals(dense_physical_spin1_staggered(L, h))
            E_rot = float_ring_spectrum(site_model(h), L).E
            @test length(E_rot) == 3^L
            @test maximum(abs.(E_phys .- E_rot)) < 1e-12
            vspec = verified_ring_spectrum(site_model(h), L)
            @test spectrum_summary(vspec)["dimension"] == 3^L
        end
    end

    @testset "Coupled Ritz seed agrees with complete spectrum on small ring" begin
        m = site_model(3 // 1)
        s4 = verified_ring_spectrum(m, 4)
        s8 = verified_ring_spectrum(m, 8)
        p8 = partial_ring_spectrum(m, 8; howmany = ritz_levels, dense_max = 1000)
        sd_full = seed_bounds(m, 4, 11 // 8; spectra = Dict(4 => s4, 8 => s8))
        sd_coup = coupled_seed_bounds(m, 4, 11 // 8; small = s4, large = p8)
        @test sd_coup.eps_s >= sd_full.eps_s
        @test sd_coup.eps_t >= sd_full.eps_t
        @test abs(Float64(sd_coup.eps_s - sd_full.eps_s)) < 1e-4
    end

    @testset "Stored certificates (fast check)" begin
        if all(h -> isfile(certificate_path(h)), FIELDS)
            for h in FIELDS
                m = site_model(h)
                small = verified_ring_spectrum(m, N0)
                large = read_partial_spectrum(partial_spectrum_path(h))
                check_point(certificate_path(h), m; n0 = N0, β0 = SEED_MAP[h],
                    params = Dict("h" => h), model_dir = ROOT, rp = site_rp(h),
                    spectra = Dict(N0 => small, 2N0 => large))
            end
            summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
            @test summary["points"] ==
                  [certificate_row(read_result(certificate_path(h), Dict{String,Any}))
                   for h in FIELDS]
        end
    end
end
