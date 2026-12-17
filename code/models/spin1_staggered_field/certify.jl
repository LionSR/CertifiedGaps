# Certifies the spin-1 Heisenberg chain in a staggered field with coupled half-length Ritz seeds
# at n₀ = 6 sites (complete verified 6-site spectrum + rigorous Rayleigh-Ritz upper bounds on the
# 14 real symmetry blocks of the 12-site ring). Writes `results/certificate_h*_n6.json`,
# `results/partial_h*_L12.json`, and `results/summary.json`.
#     julia --project=code/julia code/models/spin1_staggered_field/certify.jl [h] [--reuse-partial]
include(joinpath(@__DIR__, "src", "SpinOneStaggeredField.jl"))
BLAS.set_num_threads(1)

verify_sublattice_rotation() || error("exact sublattice rotation check failed")

args = filter(a -> !startswith(a, "--"), ARGS)
reuse_flag = "--reuse-partial" in ARGS
targets = isempty(args) ? FIELDS : [Rational{Int}(parse_rational(only(args)))]

for h in targets
    model = site_model(h)
    β0 = SEED_MAP[h]
    path = certificate_path(h)
    partial = partial_spectrum_path(h)
    reuse = reuse_flag && isfile(partial)
    seconds = @elapsed begin
        small = verified_ring_spectrum(model, N0)
        large = reuse ? read_partial_spectrum(partial) : doubled_ring_bounds(h)
    end
    reuse || write_partial_spectrum(partial, large)
    seed = coupled_seed_bounds(model, N0, β0; small, large)
    seed = merge(seed, (; eps_s = padded_defect(seed.eps_s), eps_t = padded_defect(seed.eps_t)))
    cert = certify_point(path, model; n0 = N0, β0, params = Dict("h" => h),
        model_dir = ROOT, rp = site_rp(h), seed,
        record = Dict{String,Any}(
            "spectra_seconds" => seconds,
            "partial_spectrum" => Dict(
                "path" => basename(partial),
                "sha256" => sha256_file(partial),
                "reused" => reuse),
            "defect_padding" => string(PAD)))
    println("CERTIFIED h=$h: gap >= $(cert["interval_bound_decimal"]) ",
        "(chain > $(cert["gap_lower_bound_decimal"])) ($(round(seconds; digits = 1)) s)")
    flush(stdout)
end

if all(h -> isfile(certificate_path(h)), FIELDS)
    write_result(joinpath(ROOT, "results", "summary.json"), Dict(
        "description" =>
            "Coupled n0 = 6 seeds and gap bounds of results/certificate_h*_n6.json; " *
            "every even L >= 6 sites",
        "points" => [certificate_row(read_result(certificate_path(h), Dict{String,Any}))
                     for h in FIELDS]))
end
