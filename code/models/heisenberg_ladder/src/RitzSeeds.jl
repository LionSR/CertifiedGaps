# Coupled seeds at n₀ = 6 rungs from the coupling identity: the complete verified spectrum of
# the 6-rung ring (12 spins) and rigorous Rayleigh–Ritz upper bounds on the low levels of the
# 12-rung ring (24 spins), from the core `RitzBounds`. See IDEAS.md (route 8) and METHOD.md.

"Seed length (rungs) of the coupled seeds; the doubled ring has 2n₀ = 12 rungs (24 spins)."
const RITZ_N0 = 6

"Charges (total Sᶻ) of the doubled ring whose blocks are bounded; −q is covered by the flip."
const RITZ_CHARGES = 0:2

"Levels bounded per block at |Sᶻ| = 0, 1, 2 (more levels change the defects below 10⁻⁶)."
ritz_levels(label) = (16, 16, 10)[abs(label["charge"])+1]

"""
The coupled seeds β₀ at n₀ = 6 rungs per coupling: the best β₀ on the grid 1/8 of a scan of
the interval bound over the stored Ritz bounds (`scripts/ritz_scan.jl`).
"""
const RITZ_SEEDS = Dict{Q,Q}(
    4 // 1 => 21 // 8,
    7 // 2 => 11 // 4,
    3 // 1 => 25 // 8,
    5 // 2 => 7 // 2,
    9 // 4 => 4 // 1,
    17 // 8 => 17 // 4,
)

"Grid of the padded coupled seed defects: a replay may differ from stored bounds in last bits."
const RITZ_PAD = big(10)^9

"Grid of the outward 4-rung finite-bridge gap interval."
const BRIDGE_GRID = big(10)^6

"Summary file indexing the coupled-seed certificates and finite-bridge 4-rung gaps."
const RITZ_SUMMARY = joinpath(BASE, "results", "ritz_summary.json")

"Path of the coupled-seed core certificate (J, n₀ = 6, β₀)."
ritz_certificate_path(J, β0) = joinpath(BASE, "results",
    "certificate_J$(coupling_tag(J))_n0_$(RITZ_N0)_beta_$(coupling_tag(β0)).json")

"Path of the stored Rayleigh–Ritz upper bounds of the 12-rung ring at coupling `J`."
partial_spectrum_path(J) = joinpath(BASE, "results",
    "ritz_bounds_12_rungs_J$(coupling_tag(J)).json.gz")

"""
    doubled_ring_bounds(J; progress = false) -> Vector{PartialBlock}

Rigorous upper bounds on the low levels of every block of the ring of 2n₀ = 12 rungs (24 spins)
with charge in `RITZ_CHARGES` (and their flips), `ritz_levels` levels per block, using the
core's deterministic Lanczos start vectors. Blocks of dimension ≤ 1000 are enclosed completely.
"""
doubled_ring_bounds(J; progress = false) = partial_ring_spectrum(ladder_model(J), 2RITZ_N0;
    howmany = ritz_levels, charges = RITZ_CHARGES, dense_max = 1000, progress)

"""
    padded_seed(seed) -> NamedTuple

The seed with εₛ, εₜ raised by 10⁻⁹ and rounded up to the grid 10⁻⁹ (still valid upper bounds),
so that defects of a replay (fresh 12-spin spectrum and, under `--full`, fresh 24-spin Ritz
bounds) stay below the stored ones despite platform/run-to-run variation in LAPACK/Lanczos
vectors. Used for the coupled seeds only; the n₀ = 4 certificates keep their original defects.
"""
padded_seed(seed) = merge(seed, (; eps_s = round_up(seed.eps_s + 1 // RITZ_PAD, RITZ_PAD),
    eps_t = round_up(seed.eps_t + 1 // RITZ_PAD, RITZ_PAD)))

"""
    certify_ritz(J; reuse_partial = true, progress = true) -> Dict

Certify the coupled seed at (n₀, β₀) = (6, `RITZ_SEEDS[J]`): verified spectrum of 6 rungs,
Rayleigh–Ritz bounds of 12 rungs (`doubled_ring_bounds`, read from `partial_spectrum_path(J)`
when `reuse_partial` and the file exists, else computed and written there), core
`coupled_seed_bounds` padded by `padded_seed`, and a core `certify_point` certificate. The
verified gap of the 4-rung ring covers L = 4 so the claim holds for every even L ≥ 4 rungs.
"""
function certify_ritz(J; reuse_partial = true, progress = true)
    Jq = Q(J)
    start = time()
    check_frame(Jq)
    model = ladder_model(Jq)
    rp = ladder_rp(model)
    β0 = RITZ_SEEDS[Jq]
    small = verified_ring_spectrum(model, RITZ_N0)
    ppath = partial_spectrum_path(Jq)
    if reuse_partial && isfile(ppath)
        large = read_partial_spectrum(ppath)
        println("read $ppath")
    else
        large = doubled_ring_bounds(Jq; progress)
        write_partial_spectrum(ppath, large)
    end
    seed = padded_seed(coupled_seed_bounds(model, RITZ_N0, β0; small, large))
    path = ritz_certificate_path(Jq, β0)
    route = Dict{String,Any}(
        "method" => "coupling identity: complete verified spectrum of the ring of n0 rungs, " *
            "Rayleigh-Ritz lower bounds on Z of the ring of 2n0 rungs",
        "partial_spectrum_file" => "results/" * basename(ppath),
        "partial_spectrum_sha256" => sha256_file(ppath),
        "charges" => collect(RITZ_CHARGES),
        "padding" => "defects raised by 1e-9 and rounded up to the grid 1e-9",
    )
    cert = certify_point(path, model; n0 = RITZ_N0, β0, params = point_params(Jq),
        model_dir = BASE, packages = (IntervalArithmetic, JSON3, KrylovKit), rp, seed,
        record = Dict{String,Any}("coupled_seed" => route))
    lo, hi = spectral_gap_enclosure(verified_ring_spectrum(model, 4))
    gap4 = [round_down(lo, BRIDGE_GRID), round_up(hi, BRIDGE_GRID)]
    bound = Q(cert["interval_bound_decimal"])
    gap4[1] > bound || error("the 4-rung gap does not exceed the certified bound at J = $Jq")
    row = certificate_row(cert)
    merge!(row, Dict(
        "file" => "results/" * basename(path),
        "sha256" => sha256_file(path),
        "partial_spectrum_file" => route["partial_spectrum_file"],
        "partial_spectrum_sha256" => route["partial_spectrum_sha256"],
        "gap_4_rungs_interval" => string.(gap4),
        "lengths" => "every even L >= 4 rungs: L >= 6 by the seed theorem, " *
            "L = 4 by the enclosed gap of the 4-rung ring",
        "seconds" => time() - start,
    ))
    println("RITZ J=$Jq n0=$RITZ_N0 beta0=$β0 eps_s=$(Float64(seed.eps_s)) ",
        "eps_t=$(Float64(seed.eps_t)) gap>=$(cert["interval_bound_decimal"]) ",
        "chain>$(cert["gap_lower_bound_decimal"]) gap4=$(Float64(gap4[1]))")
    flush(stdout)
    return row
end

"""
    produce_ritz(Js = sort!(collect(keys(RITZ_SEEDS)); rev = true); reuse_partial = true) -> Dict

Certify the coupled seeds for `Js` and write `results/ritz_summary.json`, keeping stored rows
for any other couplings in `RITZ_SEEDS`.
"""
function produce_ritz(Js = sort!(collect(keys(RITZ_SEEDS)); rev = true); reuse_partial = true)
    old = isfile(RITZ_SUMMARY) ? read_result(RITZ_SUMMARY)["rows"] : Any[]
    rows = Dict(q(r["J"]) => r for r in old)
    for J in Js
        rows[Q(J)] = certify_ritz(J; reuse_partial)
    end
    Set(keys(rows)) == Set(keys(RITZ_SEEDS)) ||
        error("ritz rows missing; run certify.jl ritz")
    meta = model_metadata(BASE, Dict("model" => "heisenberg_ladder", "n0" => RITZ_N0,
            "charges" => collect(RITZ_CHARGES));
        packages = (CertifiedGaps, IntervalArithmetic, JSON3, KrylovKit), certified = true)
    summary = Dict(
        "format" => "heisenberg-ladder-ritz-summary-v1",
        "rows" => [rows[J] for J in sort!(collect(keys(rows)); rev = true)],
        "scope" => "Coupled seeds at n0 = 6 rungs: complete verified spectrum of 12 spins, " *
            "rigorous Rayleigh-Ritz lower bounds on Z of 24 spins (core RitzBounds)",
        "metadata" => meta,
    )
    write_result(RITZ_SUMMARY, summary)
    println("Wrote $RITZ_SUMMARY")
    return summary
end

"""
    check_ritz_row(row; full = false) -> true

Verify one coupled-seed row of `results/ritz_summary.json`: exact frame identity, certificate
and Ritz-bound file SHA-256 hashes, seed route, core `check_point` with coupled defects
re-derived from a fresh verified 6-rung spectrum and either stored (`full = false`) or freshly
computed (`full = true`) 12-rung Ritz bounds, and the verified 4-rung gap covering L = 4.
"""
function check_ritz_row(row; full = false)
    J = q(row["J"])
    check_frame(J)
    model = ladder_model(J)
    rp = ladder_rp(model)
    β0 = q(row["beta0"])
    get(RITZ_SEEDS, J, nothing) == β0 && parse(Int, string(row["n0"])) == RITZ_N0 ||
        error("coupled seed mismatch at J = $J")
    path = joinpath(BASE, row["file"])
    sha256_file(path) == row["sha256"] || error("certificate hash mismatch at J = $J")
    cert = read_result(path)
    all(string(row[k]) == string(v) for (k, v) in certificate_row(cert)) ||
        error("summary row mismatch at J = $J")
    cert["seed"]["route"] == "coupled" || error("expected coupled seed route at J = $J")
    ppath = joinpath(BASE, row["partial_spectrum_file"])
    cert["coupled_seed"]["partial_spectrum_file"] == row["partial_spectrum_file"] &&
        cert["coupled_seed"]["partial_spectrum_sha256"] == row["partial_spectrum_sha256"] ==
        sha256_file(ppath) || error("Ritz bounds file hash mismatch at J = $J")
    small = verified_ring_spectrum(model, RITZ_N0)
    large = full ? doubled_ring_bounds(J; progress = true) : read_partial_spectrum(ppath)
    check_point(path, model; n0 = RITZ_N0, β0, params = point_params(J), model_dir = BASE,
        rp, spectra = Dict(RITZ_N0 => small, 2RITZ_N0 => large))
    lo, hi = spectral_gap_enclosure(verified_ring_spectrum(model, 4))
    gl, gh = q.(row["gap_4_rungs_interval"])
    gl <= lo <= hi <= gh && gl > Q(cert["interval_bound_decimal"]) ||
        error("4-rung finite-bridge gap check failed at J = $J")
    return true
end

"""
    check_ritz(; full = false, summary = read_result(RITZ_SUMMARY)) -> true

Verify `results/ritz_summary.json` and every coupled-seed certificate it indexes.
"""
function check_ritz(; full = false, summary = read_result(RITZ_SUMMARY))
    start = time()
    verify_model_metadata(summary["metadata"], BASE)
    summary["format"] == "heisenberg-ladder-ritz-summary-v1" ||
        error("unknown ritz summary format")
    Set(q(r["J"]) for r in summary["rows"]) == Set(keys(RITZ_SEEDS)) ||
        error("ritz rows mismatch")
    for row in summary["rows"]
        secs = @elapsed check_ritz_row(row; full)
        println("checked coupled seed J=$(row["J"]) n0=$(row["n0"]) beta0=$(row["beta0"]) ",
            "full=$full bound=$(row["interval_bound_decimal"]) ",
            "seconds=$(round(secs; digits = 1))")
        flush(stdout)
    end
    println(full ? "PASS ritz (full, fresh 24-spin Ritz bounds): " :
        "PASS ritz (fast, fresh 12-spin spectrum + stored Ritz bounds): ",
        length(summary["rows"]), " couplings; ", round(time() - start; digits = 2), " seconds")
    return true
end
