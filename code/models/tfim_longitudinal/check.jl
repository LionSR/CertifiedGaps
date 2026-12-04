# Checker for the longitudinal-field TFIM certificates (30 complete-spectrum n₀ = 6 grid
# certificates and 18 coupled n₀ = 10 Ritz certificates).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/tfim_longitudinal/check.jl [--full]
#
# Fast mode checks all 30 complete certificates against their definitions and Lean seeds, the
# seed table results/seeds.json, and all 18 coupled n₀ = 10 certificates from fresh 10-site
# verified spectra, SHA-256-pinned 20-site Ritz bounds, fresh finite bridges, and
# results/ritz_summary.json. `--full` also replays every 6-/12-site complete spectrum and every
# 20-site Rayleigh–Ritz partial spectrum from scratch.
include(joinpath(@__DIR__, "src", "LongitudinalCertificate.jl"))
include(joinpath(@__DIR__, "src", "RitzSeeds.jl"))
using .LongitudinalCertificate, .RitzSeeds, LinearAlgebra
using CertifiedGaps.GapCertificates: check_point, certificate_row
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum
using CertifiedGaps.Results: read_result, sha256_file
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational
const C = LongitudinalCertificate
BLAS.set_num_threads(1)

full = "--full" in ARGS

# Every stored certificate must belong to the 30 grid points or RITZ_POINTS so none is missed.
stored = filter(f -> startswith(f, "certificate_") && endswith(f, ".json.gz"),
    readdir(joinpath(C.ROOT, "results")))
listed = [[basename(C.certificate_path(g, h)) for (g, h) in C.points()];
          [basename(ritz_certificate_path(p.g, p.h)) for p in RITZ_POINTS]]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

C.check_grid(C.result_paths())
lean = C.lean_seeds()
for (g, h) in C.points()
    r = C.check(g, h; full, lean)
    println(basename(C.certificate_path(g, h)), ": gap > ", r["gap_lower_bound"],
        full ? "  fresh defects ≤ $(Float64(r["defect_s_upper"])), " *
               "$(Float64(r["defect_t_upper"]))" : "")
end
C.check_seed_table()

for p in RITZ_POINTS
    model = C.longitudinal(p.g, p.h)
    path = ritz_certificate_path(p.g, p.h)
    cert = read_result(path)
    record = cert["partial_spectrum"]
    partial = partial_spectrum_path(p.g, p.h)
    record["path"] == basename(partial) && record["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    fresh = nothing
    seconds = @elapsed begin
        large = full ? doubled_ring_bounds(p.g, p.h; progress = false) :
                read_partial_spectrum(partial)
        spectra = Dict(p.n0 => verified_ring_spectrum(model, p.n0), 2p.n0 => large)
        fresh = check_point(path, model; n0 = p.n0, β0 = p.β0,
            params = Dict("g" => p.g, "h" => p.h), model_dir = C.ROOT, sources = C.SOURCES,
            rp = C.rp(model), spectra)
        bound = max(parse_rational(fresh["gap_lower_bound"]),
            RationalBig(fresh["interval_bound_decimal"]))
        stored_bridge = cert["finite_bridge"]
        [parse(Int, b["L"]) for b in stored_bridge] == bridge_lengths(p.L0, p.n0) ||
            error("$(basename(path)): bridged lengths do not match L0 = $(p.L0)")
        for (b, f) in zip(stored_bridge, finite_bridge(p.g, p.h, p.L0))
            parse_rational(b["gap_lower"]) >= bound && parse_rational(f["gap_lower"]) >= bound ||
                error("$(basename(path)): L = $(f["L"]) gap is below the certified bound")
        end
    end
    println(basename(path), ": OK (L0=$(p.L0)), interval ", fresh["interval_bound_decimal"],
        full ? " (fresh Ritz, $(round(seconds; digits=1)) s)" : " ($(round(seconds; digits=1)) s)")
    flush(stdout)
end
ritz_summary = read_result(joinpath(C.ROOT, "results", "ritz_summary.json"), Dict{String,Any})
ritz_summary["points"] ==
    [certificate_row(read_result(ritz_certificate_path(p.g, p.h), Dict{String,Any}))
     for p in RITZ_POINTS] ||
    error("results/ritz_summary.json does not match the coupled certificates")
println("All $(length(C.points())) complete and $(length(RITZ_POINTS)) coupled certificates ",
    "verified", full ? " (full replay)." : ".")
