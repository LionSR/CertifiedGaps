# Scan β₀ on a grid of step 1/8 for coupled n₀ = 12 seeds from stored (or freshly computed)
# 24-site Rayleigh–Ritz upper bounds. Writes partial_<h>_L24.json if missing or `--compute`.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_staggered_field/scripts/ritz_scan.jl [h...] [--compute]
include(joinpath(@__DIR__, "..", "src", "common.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .RitzSeeds, LinearAlgebra
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: write_partial_spectrum, read_partial_spectrum
using CertifiedGaps.Recurrence: certified_gap_bound
BLAS.set_num_threads(1)

compute = "--compute" in ARGS
args = filter(a -> !startswith(a, "--"), ARGS)
fields = isempty(args) ? [p.h for p in RITZ_POINTS] : [parse_rational(a) for a in args]

const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

for h in fields
    m, cm = site_model(h), blocked_model(h)
    partial = partial_spectrum_path(h)
    t = @elapsed begin
        small = verified_ring_spectrum(cm, RITZ_N0 ÷ BLOCKING.cell)
        large = (!compute && isfile(partial)) ? read_partial_spectrum(partial) :
                doubled_ring_bounds(h; progress = true)
    end
    (!compute && isfile(partial)) || write_partial_spectrum(partial, large)
    # 24-spin lowest two levels from stored Ritz bounds (diagnostic only).
    levels = sort(reduce(vcat, [b.upper for b in large]))
    gap24 = levels[2] - levels[1]
    best = nothing
    for β in (5 // 1):(1 // 8):(11 // 1)
        s = coupled_seed_bounds(m, RITZ_N0, β; blocking = BLOCKING, small, large)
        es, et = padded(s.eps_s), padded(s.eps_t)
        b = certified_gap_bound(es, et, β).bound
        if b !== nothing && (best === nothing || b > best.bound)
            best = (; β, bound = b, eps_s = Float64(es), eps_t = Float64(et))
        end
    end
    if best === nothing
        println("h = $h: NO admissible coupled seed (t=$(round(t; digits=1))s, gap24≈$gap24)")
    else
        println("h = $h: best β0 = $(best.β), bound = $(best.bound), ",
            "εₛ ≤ $(best.eps_s), εₜ ≤ $(best.eps_t), gap24 ≈ $(round(gap24; digits=6)) ",
            "(t=$(round(t; digits=1))s)")
    end
    flush(stdout)
end
