# Floating-point seed and gap scan (diagnostic only; not certifying) for the quantum XYZ chain
# in a magnetic field at (Jx, Jy) = (-1, 1/2), across Jz and h at n₀ ∈ {6, 8}.
#     julia --project=code/julia code/models/xyz_field/scripts/scan.jl
include(joinpath(dirname(@__DIR__), "src", "XYZField.jl"))
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum

function _spec_logZ(spec, b)
    e0 = spec.E[1]
    return -b * e0 + log(sum(exp(-b * (e - e0)) for e in spec.E))
end

function scan_point(Jx, Jy, Jz, h; n0s = [6, 8], betas = 1 // 2:1 // 8:5)
    m = xyz_model(Jx, Jy, Jz, h)
    specs = Dict(L => float_ring_spectrum(m, L) for L in unique(vcat(n0s, 2 .* n0s)))
    Lmax = maximum(keys(specs))
    gap_ed = specs[Lmax].E[2] - specs[Lmax].E[1]
    rows = []
    for n0 in n0s
        best = (n0 = n0, β0 = 0 // 1, bound = 0.0, es = 1.0, et = 1.0)
        for β in betas
            bf = Float64(β)
            l1 = _spec_logZ(specs[n0], bf)
            l2 = _spec_logZ(specs[2n0], bf)
            l3 = _spec_logZ(specs[2n0], 2bf)
            es, et = 1.0 - exp(l2 - 2l1), 1.0 - exp(l3 - 2l2)
            if 0 < es < 0.25 && 0 < et < 0.25
                res = try
                    certified_gap_bound(
                        RationalBig(round(es * 1e9)) // 10^9 + 1 // 10^7,
                        RationalBig(round(et * 1e9)) // 10^9 + 1 // 10^7,
                        β)
                catch
                    nothing
                end
                if res !== nothing && res.bound !== nothing && Float64(res.bound) > best.bound
                    best = (n0 = n0, β0 = β, bound = Float64(res.bound), es = es, et = et)
                end
            end
        end
        push!(rows, best)
    end
    return gap_ed, rows
end

for Jz in [-1 // 4, -1 // 2, -1 // 1], h in [3 // 2, 1 // 1, 3 // 4, 1 // 2, 1 // 4, 1 // 8]
    gap16, rows = scan_point(-1 // 1, 1 // 2, Jz, h)
    summary = join(
        ["n0=$(r.n0) β=$(r.β0) b=$(round(r.bound; digits = 5)) " *
         "(es=$(round(r.es; digits = 4)), et=$(round(r.et; digits = 4)))" for r in rows],
        " | ")
    println("Jz=$Jz h=$h | Δ_16=$(round(gap16; digits = 5)) | $summary")
    flush(stdout)
end
