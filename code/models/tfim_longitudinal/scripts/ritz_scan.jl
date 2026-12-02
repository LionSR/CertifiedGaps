# Scan β₀ on a grid of step 1/8 for coupled n₀ = 10 seeds from stored (or freshly computed)
# 20-site Rayleigh–Ritz upper bounds. Writes partial_g<g>_h<h>_L20.json.gz if missing or
# `--compute`.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/tfim_longitudinal/scripts/ritz_scan.jl [--compute]
include(joinpath(@__DIR__, "..", "src", "LongitudinalCertificate.jl"))
include(joinpath(@__DIR__, "..", "src", "RitzSeeds.jl"))
using .LongitudinalCertificate, .RitzSeeds, LinearAlgebra
using CertifiedGaps.GapCertificates: coupled_seed_bounds
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: write_partial_spectrum, read_partial_spectrum
using CertifiedGaps.Recurrence: certified_gap_bound
const C = LongitudinalCertificate
BLAS.set_num_threads(1)

compute = "--compute" in ARGS
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

for p in RITZ_POINTS
    m = C.longitudinal(p.g, p.h)
    partial = partial_spectrum_path(p.g, p.h)
    t = @elapsed begin
        small = verified_ring_spectrum(m, RITZ_N0)
        large = (!compute && isfile(partial)) ? read_partial_spectrum(partial) :
                doubled_ring_bounds(p.g, p.h; progress = false)
    end
    (!compute && isfile(partial)) || write_partial_spectrum(partial, large)
    lvls = sort(reduce(vcat, [b.upper for b in large]))
    gap20 = lvls[2] - lvls[1]
    best = nothing
    for β in (2 // 1):(1 // 8):(35 // 1)
        s = coupled_seed_bounds(m, RITZ_N0, β; small, large)
        es, et = padded(s.eps_s), padded(s.eps_t)
        b = certified_gap_bound(es, et, β).bound
        if b !== nothing && (best === nothing || b > best.bound)
            best = (; β, bound = b, eps_s = Float64(es), eps_t = Float64(et))
        end
    end
    println("g=$(p.g) h=$(p.h): best β0=$(best === nothing ? nothing : best.β) ",
        "bound=$(best === nothing ? nothing : best.bound) gap20≈$(round(gap20; digits=6)) ",
        "($(round(t; digits=1)) s)")
    flush(stdout)
end
