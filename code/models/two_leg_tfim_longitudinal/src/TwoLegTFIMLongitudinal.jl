"""
    TwoLegTFIMLongitudinal

Coupled half-length n0 = 4 rung gap certificates for the periodic two-leg Ising ladder in
transverse and longitudinal fields,

    H_L = -sum_{j=1}^L (Z_{j,1} Z_{j+1,1} + Z_{j,2} Z_{j+1,2} + Z_{j,1} Z_{j,2})
          - g sum_{j=1}^L (X_{j,1} + X_{j,2})
          - h sum_{j=1}^L (Z_{j,1} + Z_{j,2}),

for g >= 0 and h > 0 on a periodic ring of L two-spin rungs (N = 2L spins, cell dimension d = 4).
Exact reflection positivity holds directly in the physical Z basis with no basis change and
trivial internal reflection F = I_4.
"""
module TwoLegTFIMLongitudinal

using CertifiedGaps, LinearAlgebra, JSON3
using CertifiedGaps.Results, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds, CertifiedGaps.GapCertificates

const BASE = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{BigInt}
const N0 = 4
const DEFECT_PAD = Q(1 // 10^8)

const Z = Q[1 0; 0 -1]
const X = Q[0 1; 1 0]
const I2 = Q[1 0; 0 1]
const Z1, Z2 = kron(Z, I2), kron(I2, Z)
const X1, X2 = kron(X, I2), kron(I2, X)
const HBOND = -(kron(Z1, Z1) + kron(Z2, Z2))
const LEG_SWAP = swap_matrix(2)

__init__() = BLAS.set_num_threads(1)

"Two-leg Ising ladder in transverse field g and longitudinal field h in the physical Z basis."
function ladder_model(g::Rational, h::Rational)
    gq, hq = Q(g), Q(h)
    o = -Z1 * Z2 - gq * (X1 + X2) - hq * (Z1 + Z2)
    return RingModel(4, HBOND, o;
        symmetries = [LEG_SWAP],
        reflection = Matrix{Int}(I, 4, 4),
        name = "two-leg Ising ladder (g=$gq, h=$hq)")
end

"Exact reflection-positivity certificate -h_bond = Z1 otimes Z1 + Z2 otimes Z2."
ladder_rp(m::RingModel) = rp_certificate(m; factors = [Z1, Z2])

"Number of lowest Ritz levels kept per symmetry block of the L = 8 ring."
function howmany_8(label)
    return (label["momentum"] == 0 && get(label, "symmetries", [1]) == [1]) ? 24 : 12
end

"Pad coupled seed defects upward by DEFECT_PAD for cross-platform BLAS/Krylov replay stability."
function pad_seed(sb)
    return merge(sb, (; eps_s = sb.eps_s + DEFECT_PAD, eps_t = sb.eps_t + DEFECT_PAD))
end

"Canonical certified parameter points: (g, h, beta0)."
const POINTS = [
    (Q(1 // 2), Q(1 // 1), Q(19 // 8)),
    (Q(1 // 2), Q(1 // 2), Q(5 // 2)),
    (Q(1 // 2), Q(1 // 4), Q(27 // 8)),
    (Q(1 // 2), Q(1 // 8), Q(4 // 1)),
    (Q(1 // 1), Q(1 // 1), Q(15 // 8)),
    (Q(1 // 1), Q(1 // 2), Q(15 // 8)),
    (Q(1 // 1), Q(1 // 4), Q(19 // 8)),
    (Q(1 // 1), Q(1 // 8), Q(4 // 1)),
    (Q(3 // 2), Q(1 // 1), Q(3 // 2)),
    (Q(3 // 2), Q(1 // 2), Q(13 // 8)),
    (Q(3 // 2), Q(1 // 4), Q(2 // 1)),
    (Q(3 // 2), Q(1 // 8), Q(25 // 8)),
    (Q(2 // 1), Q(1 // 1), Q(11 // 8)),
    (Q(2 // 1), Q(1 // 2), Q(3 // 2)),
    (Q(2 // 1), Q(1 // 4), Q(15 // 8)),
    (Q(3 // 1), Q(1 // 1), Q(9 // 8)),
    (Q(3 // 1), Q(1 // 2), Q(5 // 4)),
    (Q(3 // 1), Q(1 // 4), Q(3 // 2)),
]

function rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

function rat_str(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
end

stem(g::Rational, h::Rational) = "g$(rat_tag(g))_h$(rat_tag(h))"
cert_path(g::Rational, h::Rational) = joinpath(BASE, "results", "certificate_$(stem(g, h))_n4.json")
partial_rel(g::Rational, h::Rational) = "results/partial_$(stem(g, h))_L8.json"

"Produce all 18 coupled n0 = 4 Ritz certificates and write results/summary.json."
function produce()
    rows = Dict{String, Any}[]
    for (g, h, β0) in POINTS
        t0 = time()
        m = ladder_model(g, h)
        rp = ladder_rp(m)
        b4 = verified_ring_spectrum(m, N0)
        part8 = partial_ring_spectrum(m, 2 * N0; howmany = howmany_8)
        prel = partial_rel(g, h)
        pabs = joinpath(BASE, prel)
        write_partial_spectrum(pabs, part8)
        phash = sha256_file(pabs)
        sb = pad_seed(coupled_seed_bounds(m, N0, β0; small = b4, large = part8))
        path = cert_path(g, h)
        res = certify_point(path, m;
            n0 = N0, β0 = β0, rp = rp, seed = sb,
            params = Dict("g" => rat_str(g), "h" => rat_str(h)),
            model_dir = BASE,
            record = Dict(
                "partial_spectrum_file" => prel,
                "partial_spectrum_sha256" => phash,
            ))
        dt = round(time() - t0; digits = 1)
        println("CERTIFIED g=$(rat_str(g)), h=$(rat_str(h)): " *
            "gap >= $(res["interval_bound_decimal"]) " *
            "(chain > $(res["gap_lower_bound_decimal"])) ($dt s)")
        push!(rows, Dict{String, Any}(
            "g" => rat_str(g),
            "h" => rat_str(h),
            "n0" => N0,
            "beta0" => res["seed"]["beta0"],
            "eps_s" => res["seed"]["eps_s"],
            "eps_t" => res["seed"]["eps_t"],
            "interval_bound_decimal" => res["interval_bound_decimal"],
            "gap_lower_bound" => res["gap_lower_bound"],
            "gap_lower_bound_decimal" => res["gap_lower_bound_decimal"],
        ))
    end
    summary = Dict{String, Any}(
        "description" => "Coupled n0 = 4 rung seeds and gap bounds of " *
            "results/certificate_g*_h*_n4.json; every even L >= 4 rungs (N >= 8 spins)",
        "points" => rows,
    )
    write_result(joinpath(BASE, "results", "summary.json"), summary)
    return summary
end

"Verify all 18 certificates (full = true replays fresh L = 8 sparse Rayleigh-Ritz solves)."
function check(; full::Bool = false)
    summary = JSON3.read(read(joinpath(BASE, "results", "summary.json"), String))
    length(summary["points"]) == length(POINTS) || error("summary point count mismatch")
    for (idx, (g, h, β0)) in enumerate(POINTS)
        t0 = time()
        m = ladder_model(g, h)
        rp = ladder_rp(m)
        path = cert_path(g, h)
        cert = read_result(path)
        prel = partial_rel(g, h)
        pabs = joinpath(BASE, prel)
        cert["partial_spectrum_file"] == prel || error("partial_spectrum_file mismatch")
        sha256_file(pabs) == cert["partial_spectrum_sha256"] ||
            error("partial_spectrum_sha256 mismatch for $prel")
        b4 = verified_ring_spectrum(m, N0)
        part8 = full ?
            partial_ring_spectrum(m, 2 * N0; howmany = howmany_8) :
            read_partial_spectrum(pabs)
        check_point(path, m;
            n0 = N0, β0 = β0, rp = rp,
            params = Dict("g" => rat_str(g), "h" => rat_str(h)),
            model_dir = BASE,
            spectra = Dict(N0 => b4, 2 * N0 => part8))
        row = summary["points"][idx]
        row["g"] == rat_str(g) && row["h"] == rat_str(h) || error("summary param mismatch")
        row["eps_s"] == cert["seed"]["eps_s"] || error("summary eps_s mismatch")
        row["eps_t"] == cert["seed"]["eps_t"] || error("summary eps_t mismatch")
        row["gap_lower_bound"] == cert["gap_lower_bound"] || error("summary chain mismatch")
        dt = round(time() - t0; digits = 1)
        mode = full ? "with fresh L=8 Ritz" : "(fast)"
        println("g=$(rat_str(g)), h=$(rat_str(h)): verified $mode in $dt s")
    end
    println("all $(length(POINTS)) certificates and the summary verified")
    return true
end

export Q, N0, ladder_model, ladder_rp, POINTS, produce, check

end
