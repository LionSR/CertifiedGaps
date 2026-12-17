# Certifies the three-leg transverse-field Ising ladder with coupled odd-seed Ritz bounds at
# n₀ = 3 rungs (complete verified 3-rung spectrum + rigorous Rayleigh-Ritz upper bounds on all 16
# real symmetry blocks of the 6-rung ring, justified by X_β ⪰ 0).
# Writes `results/certificate_g*_n3.json`, `results/partial_g*_L6.json`, and `results/summary.json`.
#     julia --project=code/julia code/models/three_leg_tfim/certify.jl [g] [--reuse-partial]
include(joinpath(@__DIR__, "src", "ThreeLegTFIM.jl"))
BLAS.set_num_threads(1)

args = filter(a -> !startswith(a, "--"), ARGS)
reuse_flag = "--reuse-partial" in ARGS
targets = isempty(args) ? FIELDS : [Rational{Int}(parse_rational(only(args)))]

for g in targets
    model = ladder_model(g)
    β0 = SEED_MAP[g]
    path = certificate_path(g)
    partial = partial_spectrum_path(g)
    reuse = reuse_flag && isfile(partial)
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, N0)
        large = reuse ? read_partial_spectrum(partial) : doubled_ring_bounds(g)
    end
    reuse || write_partial_spectrum(partial, large)
    seed = coupled_seed_bounds(model, N0, β0; small, large,
        positive_transfer = POSITIVE_TRANSFER)
    seed = merge(seed, (; eps_s = padded_defect(seed.eps_s), eps_t = padded_defect(seed.eps_t)))
    cert = certify_point(path, model; n0 = N0, β0, params = Dict("g" => g),
        model_dir = ROOT, rp = ladder_rp(g), positive_transfer = POSITIVE_TRANSFER, seed,
        record = Dict{String,Any}(
            "spectra_seconds" => seconds,
            "partial_spectrum" => Dict(
                "path" => basename(partial),
                "sha256" => sha256_file(partial),
                "reused" => reuse),
            "defect_padding" => string(PAD)))
    println("CERTIFIED g=$g: gap >= $(cert["interval_bound_decimal"]) ",
        "(chain > $(cert["gap_lower_bound_decimal"])) ($(round(seconds; digits = 1)) s)")
    flush(stdout)
end

if all(g -> isfile(certificate_path(g)), FIELDS)
    write_result(joinpath(ROOT, "results", "summary.json"), Dict(
        "description" =>
            "Coupled odd n0 = 3 rung seeds and gap bounds of results/certificate_g*_n3.json; " *
            "every even L >= 4 rungs (N >= 12 spins)",
        "points" => [certificate_row(read_result(certificate_path(g), Dict{String,Any}))
                     for g in FIELDS]))
end
