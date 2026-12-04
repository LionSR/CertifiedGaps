# Checker for the staggered-field Heisenberg certificates (core format).
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_staggered_field/check.jl          # fast
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_staggered_field/check.jl --full   # + spectra & Ritz replay
#
# Checks every complete-spectrum n₀ = 8 certificate (`SEEDS`, with Lean seed hypotheses via
# `lean_points`) and every coupled n₀ = 12 certificate (`RITZ_POINTS`, with fresh 12-site
# verified spectrum, SHA-256-pinned 24-site Ritz bounds or `--full` recomputation, and fresh
# verified finite bridge at L ∈ {8, 10}), plus exact sublattice frame changes and both summaries.
include(joinpath(@__DIR__, "src", "common.jl"))
include(joinpath(@__DIR__, "src", "RitzSeeds.jl"))
using .RitzSeeds
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum
BLAS.set_num_threads(1)

full = "--full" in ARGS
lean = Dict(p.params => p for p in lean_points(LEAN))

# Every stored certificate must belong to SEEDS or RITZ_POINTS so none goes unchecked.
stored = filter(f -> startswith(f, "certificate_"), readdir(joinpath(ROOT, "results")))
listed = [[basename(certificate_path(h)) for h in FIELDS];
          [basename(ritz_certificate_path(p.h)) for p in RITZ_POINTS]]
Set(stored) == Set(listed) || error("results/ holds certificates $stored, listed $listed")

# Exact sublattice rotation from the physical two-site chain to the blocked rotated model.
for h in unique([FIELDS; [p.h for p in RITZ_POINTS]])
    physical = RingModel(4, kron(I2, physical_bond(), I2),
        physical_bond() + h * kron(Z, I2) - h * kron(I2, Z))
    is_frame_change(physical, cell_model(site_model(h), 2), kron(U, I2)) ||
        error("h = $h: exact sublattice frame change fails")
end

for (h, β0) in SEEDS
    seconds = @elapsed check_point(certificate_path(h), site_model(h); point(h)...,
        lean = lean[[h, β0]], spectra = full)
    println("h = $h (n0=8): certificate checked", full ? " with spectra" : "",
        " in $(round(seconds; digits = 1)) s")
    flush(stdout)
end
summary = read_result(joinpath(ROOT, "results", "summary.json"), Dict{String,Any})
summary["points"] ==
    [certificate_row(read_result(certificate_path(h), Dict{String,Any})) for h in FIELDS] ||
    error("results/summary.json does not match the certificates")

for p in RITZ_POINTS
    model, cm = site_model(p.h), blocked_model(p.h)
    path = ritz_certificate_path(p.h)
    cert = read_result(path)
    record = cert["partial_spectrum"]
    partial = partial_spectrum_path(p.h)
    record["path"] == basename(partial) && record["sha256"] == sha256_file(partial) ||
        error("$(basename(partial)) is not the partial spectrum pinned by $(basename(path))")
    fresh = nothing
    seconds = @elapsed begin
        large = full ? doubled_ring_bounds(p.h; progress = true) : read_partial_spectrum(partial)
        spectra = Dict(p.n0 => verified_ring_spectrum(cm, p.n0 ÷ BLOCKING.cell), 2p.n0 => large)
        fresh = check_point(path, model; n0 = p.n0, β0 = p.β0, params = Dict("h" => p.h),
            model_dir = ROOT, sources = SOURCES, rp = site_rp(p.h), blocking = BLOCKING, spectra)
        bound = max(parse_rational(fresh["gap_lower_bound"]),
            RationalBig(fresh["interval_bound_decimal"]))
        stored_bridge = cert["finite_bridge"]
        [parse(Int, b["L"]) for b in stored_bridge] == collect(BRIDGE_LENGTHS) ||
            error("$(basename(path)): bridged lengths are not $(BRIDGE_LENGTHS)")
        for (b, f) in zip(stored_bridge, finite_bridge(p.h))
            parse_rational(b["gap_lower"]) >= bound && parse_rational(f["gap_lower"]) >= bound ||
                error("$(basename(path)): the L = $(f["L"]) gap is below the certified bound")
        end
    end
    println("h = $(p.h) (n0=$(p.n0)): certificate checked", full ? " with fresh Ritz bounds" : "",
        " in $(round(seconds; digits = 1)) s (interval $(fresh["interval_bound_decimal"]))")
    flush(stdout)
end
ritz_summary = read_result(joinpath(ROOT, "results", "ritz_summary.json"), Dict{String,Any})
ritz_summary["points"] ==
    [certificate_row(read_result(ritz_certificate_path(p.h), Dict{String,Any}))
     for p in RITZ_POINTS] ||
    error("results/ritz_summary.json does not match the coupled certificates")
println("all $(length(SEEDS)) complete and $(length(RITZ_POINTS)) coupled certificates verified")
