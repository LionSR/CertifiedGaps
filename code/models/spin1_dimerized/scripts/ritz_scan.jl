# β₀ scan of the coupled seed n₀ = 3 at δ = d/10 (screening; the certificate is certify.jl).
#
#     julia --project=code/julia code/models/spin1_dimerized/scripts/ritz_scan.jl [d] [partial]
#
# Reads Rayleigh–Ritz bounds of the 6-cell ring (`partial`, default the stored
# results/partial_d<d>_L6.json written by `certify.jl <d> --ritz`; computed with
# `doubled_ring_bounds` and written there if the file does not exist), encloses the
# 3-cell spectrum and evaluates the core `coupled_seed_bounds` and `certified_gap_bound` on the grid
# β₀ ∈ 3:1/16:6. Each row is rigorous for its β₀ relative to the stored Ritz bounds, but the
# scan is only used to choose β₀; results/ritz_scan_d<d>.json records the grid.
include(joinpath(dirname(@__DIR__), "src", "DimerizedCertificate.jl"))
using .DimerizedCertificate, CertifiedGaps, CertifiedGaps.Results
using CertifiedGaps.GapCertificates: coupled_seed_bounds
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: read_partial_spectrum, write_partial_spectrum
const D = DimerizedCertificate

δ = length(ARGS) > 0 ? parse(Int, ARGS[1]) // 10 : 9 // 10
n0 = 3
partial = length(ARGS) > 1 ? ARGS[2] :
          joinpath(D.ROOT, "results", "partial_d$(Int(10δ))_L$(2n0).json")
model = D.dimerized(δ)
small = verified_ring_spectrum(model, n0)
large = if isfile(partial)
    read_partial_spectrum(partial)
else
    b = D.doubled_ring_bounds(δ; n0)
    write_partial_spectrum(partial, b)
    b
end
rows = map(3//1:1//16:6//1) do β
    s = coupled_seed_bounds(model, n0, β; small, large, positive_transfer = D.POSITIVE_TRANSFER)
    εs, εt = Float64(s.eps_s), Float64(s.eps_t)
    r = CertifiedGaps.certified_gap_bound(εs, εt, Float64(β))
    Dict{String,Any}("beta0" => D.str(β), "eps_s" => εs, "eps_t" => εt,
        "bound" => r === nothing ? nothing : r.bound)
end
admissible = filter(r -> r["bound"] !== nothing, rows)
best = isempty(admissible) ? nothing : argmax(r -> r["bound"], admissible)
for r in rows
    println(r["beta0"], "  εₛ = ", r["eps_s"], "  εₜ = ", r["eps_t"], "  bound = ", r["bound"])
end
println("best: ", best)
config = Dict("delta" => D.str(δ), "n0" => n0, "partial" => basename(partial))
write_result(joinpath(D.ROOT, "results", "ritz_scan_d$(Int(10δ)).json"),
    Dict("metadata" => model_metadata(D.ROOT, config), "rows" => rows, "best" => best))
