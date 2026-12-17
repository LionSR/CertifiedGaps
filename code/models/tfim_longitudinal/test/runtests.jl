# Fast tests: model frame, reflection and RP, verified spectra against independent ED, the fast
# checks of all 30 certificates, tamper detection, one full replay and the seed table.
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "src", "LongitudinalCertificate.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .LongitudinalCertificate, .RitzSeeds, CertifiedGaps, CertifiedGaps.Results
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, log_partition_enclosure
using CertifiedGaps.RitzBounds: PartialBlock, read_partial_spectrum
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational
using CertifiedGaps.ExactDiagonalization: Chain, ring_bonds, spectrum
using CertifiedGaps.Models: tfim_logZ
using IntervalArithmetic: in_interval
const C = LongitudinalCertificate

# Independently written Pauli matrices.
const PX, PZ = Rational{BigInt}[0 1; 1 0], Rational{BigInt}[1 0; 0 -1]
levels(spec) = sort(reduce(vcat, [repeat(s.centers, s.multiplicity) for s in spec]))

@testset "Frame, reflection and exact RP" begin
    for (g, h) in C.points()
        m = C.longitudinal(g, h)
        # The certificate frame is the physical one: the frame unitary is the identity.
        @test is_frame_change(RingModel(2, -kron(PZ, PZ), -g * PX - h * PZ), m, I(2))
        @test m.reflection == I(2)
        @test verify_rp(m, C.rp(m)) && verify_rp(m, rp_certificate(m))
        @test isreal_model(m) && all(iszero, m.charge)
    end
    # The site reflection must map the bond to its mirror image: a non-symmetric bond fails.
    @test_throws ArgumentError RingModel(2, -kron(PZ, PX) - kron(PX, PZ) + kron(PZ, PX);
        reflection = I(2))
end

@testset "Verified spectra against computational-basis ED" begin
    for (g, h) in ((1//4, 1//20), (1//1, 1//4), (2//1, 1//1)), L in (4, 6)
        spec = verified_ring_spectrum(C.longitudinal(g, h), L)
        chain = Chain(2, ring_bonds(-Float64.(kron(PZ, PZ)));
            onsite = Float64.(-g * PX - h * PZ))
        @test maximum(abs, levels(spec) - spectrum(chain, L; dense_max = 2^L).E) < 1e-12
    end
    # h = 0: the enclosure contains the free-fermion log Z.
    z = log_partition_enclosure(verified_ring_spectrum(C.longitudinal(2//1, 0//1), 8), 3//2)
    @test in_interval(Float64(tfim_logZ(8, 3//2, 2)), z)
end

lean = C.lean_seeds()
@testset "Fast checks of all certificates" begin
    @test C.check_grid(C.result_paths())
    for (g, h) in C.points()
        @test C.check(g, h; lean)["gap_lower_bound"] ==
              read_result(C.certificate_path(g, h))["gap_lower_bound"]
    end
end

@testset "Tampering is detected" begin
    g, h = 1//1, 1//20
    dir = mktempdir()
    # A copy of the stored certificate with one field changed, at a path of the same name.
    function tampered(f)
        c = read_result(C.certificate_path(g, h))
        f(c)
        path = joinpath(dir, basename(C.certificate_path(g, h)))
        write_result(path, c)
        path
    end
    fails(f; full = false, lean = lean) =
        (@test_throws Exception C.check(g, h; path = tampered(f), full, lean))
    @test C.check(g, h; path = tampered(identity), lean)["gap_lower_bound"] ==
          read_result(C.certificate_path(g, h))["gap_lower_bound"]
    fails(c -> c["seed"]["eps_s"] = "1//100")
    fails(c -> c["gap_lower_bound"] = "1//10")
    fails(c -> c["interval_bound_decimal"] = 0.08)
    fails(c -> c["seed"]["beta0"] = "7//1")
    fails(c -> c["params"]["h"] = "1//10")
    fails(c -> c["model"]["onsite"]["re"][1][1] = "-1//10")
    fails(c -> delete!(c["model"], "reflection"))
    fails(c -> c["metadata"]["source_sha256"]["models/tfim_longitudinal/check.jl"] = "0"^64)
    # Stored defects above the Lean seed defects fail even when the certificate is consistent.
    fails(identity; lean = Dict((g, h) => (s = 18//100, t = 1//100)))
    # A stored εₛ below the fresh enclosure (≈ 0.18399987) fails the full replay.
    fails(c -> c["seed"]["eps_s"] = "18399//100000"; full = true)
end

@testset "Full replay of the critical point g = 1, h = 1/20" begin
    r = C.check(1//1, 1//20; full = true, lean)
    @test r["defect_s_upper"] <= 0.184 && r["defect_t_upper"] <= 0.0075
end

@testset "Seed table" begin
    @test C.check_seed_table()
    @test length(read_result(joinpath(C.ROOT, "results", "seeds.json"))["points"]) == 30
    @test length(lean) == 30
end

@testset "Coupled n0 = 10 Ritz seeds and finite bridge" begin
    # Verify exact frame, reflection, and RP at new smaller-h points.
    for p in RITZ_POINTS
        m = C.longitudinal(p.g, p.h)
        @test is_frame_change(RingModel(2, -kron(PZ, PZ), -p.g * PX - p.h * PZ), m, I(2))
        @test verify_rp(m, C.rp(m))
    end
    # Check the E8-line new point (1, 3/100) and unbridged (1/4, 1/40).
    for (g, h, expected_bridge) in ((1 // 1, 3 // 100, [6, 8]), (1 // 4, 1 // 40, Int[]))
        p = only(filter(q -> (q.g, q.h) == (g, h), RITZ_POINTS))
        path = ritz_certificate_path(g, h)
        cert = read_result(path)
        @test cert["seed"]["route"] == "coupled"
        @test cert["partial_spectrum"]["sha256"] == sha256_file(partial_spectrum_path(g, h))
        large = read_partial_spectrum(partial_spectrum_path(g, h))
        @test length(large) == 11
        small = verified_ring_spectrum(C.longitudinal(g, h), p.n0)
        rechecked = check_point(path, C.longitudinal(g, h); n0 = p.n0, β0 = p.β0,
            params = Dict("g" => g, "h" => h), model_dir = C.ROOT, sources = C.SOURCES,
            rp = C.rp(C.longitudinal(g, h)), spectra = Dict(p.n0 => small, 2p.n0 => large))
        @test rechecked["interval_bound_decimal"] == cert["interval_bound_decimal"]
        bridge = finite_bridge(g, h, p.L0)
        @test [b["L"] for b in bridge] == expected_bridge
        bound = RationalBig(cert["interval_bound_decimal"])
        @test all(parse_rational(b["gap_lower"]) >= bound for b in bridge)
        # Tampering: raising the partial-spectrum upper bounds must fail.
        weaker = [PartialBlock(b.upper .+ 1e-4, b.multiplicity, b.label) for b in large]
        @test_throws ErrorException check_certificate(cert;
            spectra = Dict(p.n0 => small, 2p.n0 => weaker))
    end
end
