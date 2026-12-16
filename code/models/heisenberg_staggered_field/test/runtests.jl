# Fast unit tests of the model definitions in src/common.jl: the exact sublattice rotation to the
# RP frame, the RP data, the cell charge, and the verified spectra against an independent
# physical-frame exact diagonalization. The stored certificates are checked by check.jl.
using Test
include(joinpath(@__DIR__, "..", "src", "common.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .RitzSeeds
using CertifiedGaps.ExactDiagonalization: spectrum
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum

const ALL_FIELDS = unique([FIELDS; [p.h for p in RITZ_POINTS]])

@testset "exact sublattice rotation to the RP frame" begin
    @test U * U' == I2 && U * X * U' == -X && U * J * U' == J && U * Z * U' == -Z
    for h in ALL_FIELDS
        # Physical H = Σ S·S − h Σ_j (−1)^j Sᶻ_j in two-site cells (a, b) = (2x − 1, 2x): the
        # field is +hZ on a and −hZ on b. Rotating a by U gives the blocked rotated model on
        # every ring of cells, that is, on every even ring of sites.
        physical = RingModel(4, kron(I2, physical_bond(), I2),
            physical_bond() + h * kron(Z, I2) - h * kron(I2, Z))
        @test is_frame_change(physical, cell_model(site_model(h), 2), kron(U, I2))
    end
end

@testset "RP data, reflection and the two-site cell charge" begin
    for h in ALL_FIELDS
        m = site_model(h)
        @test verify_rp(m, site_rp(h)) && isreal_model(m) && m.reflection == I2
        # In cells (a, b) the charge Sᶻ_a − Sᶻ_b is minus the physical Sᶻ (U flips site a).
        @test BLOCKING.charge == [Int(Z[a, a] - Z[b, b]) for a in 1:2 for b in 1:2]
        @test cell_model(m, BLOCKING.cell; charge = BLOCKING.charge).d == 4
        # The cell swap mirrors the bond but reverses the cell charge, so the blocked model
        # cannot carry it as a reflection.
        swap = swap_matrix(2)
        @test_throws ArgumentError cell_model(m, 2; charge = BLOCKING.charge, reflection = swap)
        @test cell_model(m, 2; reflection = swap).reflection == swap
    end
end

@testset "verified spectra against physical-frame ED" begin
    ref(L) = spectrum(CertifiedGaps.Models.staggered_heisenberg(3 // 4).chain, L;
        dense_max = 10^6).E
    levels(spec) = sort(reduce(vcat, [repeat(s.centers, s.multiplicity) for s in spec]))
    # The site model (Sᶻ parity, real reflection blocks) and the blocked cell model.
    for L in (4, 6)
        @test maximum(abs, levels(verified_ring_spectrum(site_model(3 // 4), L)) - ref(L)) <
              1e-12
    end
    cell = cell_model(site_model(3 // 4), BLOCKING.cell; charge = BLOCKING.charge)
    @test maximum(abs, levels(verified_ring_spectrum(cell, 4)) - ref(8)) < 1e-12
end

@testset "coupled n0 = 12 Ritz seeds and finite bridge" begin
    # Verify finite bridge and stored partial spectrum consistency at h = 3/20.
    p = only(filter(q -> q.h == 3 // 20, RITZ_POINTS))
    cert = read_result(ritz_certificate_path(p.h))
    @test cert["seed"]["route"] == "coupled" && haskey(cert, "blocking")
    @test cert["partial_spectrum"]["sha256"] == sha256_file(partial_spectrum_path(p.h))
    large = read_partial_spectrum(partial_spectrum_path(p.h))
    @test length(large) == 21
    @test Set(b.label["charge"] for b in large) == Set(RITZ_CHARGES)
    small = verified_ring_spectrum(blocked_model(p.h), p.n0 ÷ BLOCKING.cell)
    rechecked = check_point(ritz_certificate_path(p.h), site_model(p.h); n0 = p.n0, β0 = p.β0,
        params = Dict("h" => p.h), model_dir = ROOT, sources = SOURCES, rp = site_rp(p.h),
        blocking = BLOCKING, spectra = Dict(p.n0 => small, 2p.n0 => large))
    @test rechecked["interval_bound_decimal"] == cert["interval_bound_decimal"]
    # Finite bridge gaps at L = 8, 10 strictly exceed the certified bound.
    bound = RationalBig(cert["interval_bound_decimal"])
    bridge = finite_bridge(p.h)
    @test [b["L"] for b in bridge] == [8, 10]
    @test all(parse_rational(b["gap_lower"]) > bound for b in bridge)
    # Tampering: a weaker partial spectrum must be rejected.
    weaker = [b for b in large if b.label["charge"] == 0]
    @test_throws ErrorException check_certificate(cert;
        spectra = Dict(p.n0 => small, 2p.n0 => weaker))
end
