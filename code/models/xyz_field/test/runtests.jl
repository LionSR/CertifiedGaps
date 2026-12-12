# Unit and regression tests for the quantum XYZ chain in a magnetic field.
#     julia --project=code/julia code/models/xyz_field/test/runtests.jl
using Test, LinearAlgebra
include(joinpath(dirname(@__DIR__), "src", "XYZField.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum, verified_ring_spectrum,
    spectrum_summary

function dense_xyz_hamiltonian(L, Jx, Jy, Jz, h)
    Xf = Float64[0 1; 1 0]
    Yf = ComplexF64[0 -im; im 0]
    Zf = Float64[1 0; 0 -1]
    Id = Matrix{Float64}(I, 2, 2)
    onsite = -Float64(h) * Zf
    dim = 2^L
    H = zeros(Float64, dim, dim)
    for j in 1:L
        # On-site term on site j
        op = ones(Float64, 1, 1)
        for s in 1:L
            op = kron(op, s == j ? onsite : Id)
        end
        H .+= op
    end
    for j in 1:L
        jp = mod1(j + 1, L)
        for (J, A, B) in ((Float64(Jx), Xf, Xf), (Float64(Jy), [0 -1; 1 0], [0 1; -1 0]),
                          (Float64(Jz), Zf, Zf))
            # Y⊗Y = (iY)⊗(-iY) = (-iY)⊗(iY); explicit real product matches hbond
            op = ones(Float64, 1, 1)
            for s in 1:L
                op = kron(op, s == j ? A : (s == jp ? B : Id))
            end
            H .+= J * op
        end
    end
    return Symmetric(H)
end

@testset "XYZ chain in a magnetic field" begin
    @testset "Exact complex Pauli bond identity" begin
        Yc = Complex{RationalBig}[0 -im; im 0]
        for (Jx, Jy, Jz) in [(-1 // 1, 1 // 2, -1 // 4), (-1 // 1, 1 // 2, -1 // 2),
                             (-1 // 1, 1 // 2, -1 // 1), (-3 // 4, 2 // 5, -7 // 8)]
            phys = Jx * kron(X, X) + Jy * kron(Yc, Yc) + Jz * kron(Z, Z)
            @test phys == exact_matrix(xyz_bond(Jx, Jy, Jz))
        end
    end

    @testset "Exact reflection positivity and LDL check" begin
        for p in POINTS
            m = xyz_model(p)
            rp = xyz_rp(p)
            @test verify_rp(m, rp)
            @test isreal_model(m)
            @test verify_rp(m, rp_certificate(m))
        end
        @test_throws ArgumentError xyz_rp(1 // 1, 1 // 2, -1 // 4, 1 // 1)
        @test_throws ArgumentError xyz_rp(-1 // 1, -1 // 2, -1 // 4, 1 // 1)
        @test_throws ArgumentError xyz_rp(-1 // 1, 1 // 2, 1 // 4, 1 // 1)
    end

    @testset "Symmetry blocks match dense Hamiltonian" begin
        for (Jx, Jy, Jz, h) in [(-1 // 1, 1 // 2, -1 // 4, 1 // 1),
                                (-1 // 1, 1 // 2, -1 // 1, 1 // 4)]
            m = xyz_model(Jx, Jy, Jz, h)
            for L in (4, 6)
                E_dense = eigvals(dense_xyz_hamiltonian(L, Jx, Jy, Jz, h))
                E_blocks = float_ring_spectrum(m, L).E
                @test length(E_blocks) == 2^L
                @test maximum(abs.(E_dense .- E_blocks)) < 1e-12
                vspec = verified_ring_spectrum(m, L)
                @test spectrum_summary(vspec)["dimension"] == 2^L
            end
        end
    end

    @testset "Free-fermion limit Jz = 0 exact partition function" begin
        # Compare Jz = 0 against the exact finite-L free-fermion XY partition function.
        Jx, Jy, h, L, β = -1 // 1, 1 // 2, 1 // 1, 10, 1.5
        m = xyz_model(Jx, Jy, 0 // 1, h)
        @test verify_rp(m, xyz_rp(Jx, Jy, 0 // 1, h))
        spec = float_ring_spectrum(m, L)
        Z_ed = sum(exp(-β * e) for e in spec.E)
        ε(k) = 2 * sqrt((Float64(h) - Float64(Jx + Jy) * cos(k))^2 +
                        (Float64(Jx - Jy) * sin(k))^2)
        ns = [2π * (j + 0.5) / L for j in 0:(L - 1)]
        rm = [2π * j / L for j in 0:(L - 1)]
        Z_ff = 0.5 * (prod(2cosh(β * ε(k) / 2) for k in ns) +
                      prod(2sinh(β * ε(k) / 2) for k in ns) +
                      prod(2cosh(β * ε(k) / 2) for k in rm) -
                      prod(2sinh(β * ε(k) / 2) for k in rm))
        @test isapprox(Z_ed, Z_ff; rtol = 1e-11)
    end

    @testset "Stored certificates (fast check)" begin
        if all(p -> isfile(certificate_path(p)), POINTS)
            for p in POINTS
                check_point(certificate_path(p), xyz_model(p); point(p)..., spectra = false)
            end
            summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
            @test summary["points"] ==
                  [certificate_row(read_result(certificate_path(p), Dict{String,Any}))
                   for p in POINTS]
        end
    end
end
