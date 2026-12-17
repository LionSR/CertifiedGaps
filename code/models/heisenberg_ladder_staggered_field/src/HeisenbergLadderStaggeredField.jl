"""
    HeisenbergLadderStaggeredField

Coupled half-length n0 = 4 rung gap certificates for the periodic two-leg spin-1/2 Heisenberg
ladder in a checkerboard staggered Neel field,

    H_L = sum_{j=1}^L sum_{a=1}^2 S_{a,j} . S_{a,j+1}
        + Jperp sum_{j=1}^L S_{1,j} . S_{2,j}
        + h sum_{j=1}^L (-1)^j (S^z_{1,j} - S^z_{2,j}),

for Jperp > 0 and h > 0 on a periodic ring of L rungs (N = 2L spin-1/2 sites, cell dimension
d = 4). On every even ring, the checkerboard sublattice rotation U = prod_{i in B} exp(i pi S^y)
maps H_L onto a translation-invariant reflection-positive ring with trivial internal reflection
F = I_4 and uniform real on-site field +h (S^z_1 + S^z_2).
"""
module HeisenbergLadderStaggeredField

using CertifiedGaps, LinearAlgebra, JSON3
using CertifiedGaps.Results, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds, CertifiedGaps.GapCertificates
using CertifiedGaps.Spins: exact_spin_half

const BASE = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{BigInt}
const N0 = 4
const DEFECT_PAD = Q(1 // 10^8)

const SPIN = exact_spin_half(Q)
const X, A, Z, I2 = SPIN.x, SPIN.iy, SPIN.z, SPIN.id
const RUNG_EXCH = kron(X, X) + kron(A, A) + kron(Z, Z)
const HBOND = -(kron(kron(X, I2), kron(X, I2)) + kron(kron(A, I2), kron(A, I2)) +
                kron(kron(Z, I2), kron(Z, I2)) + kron(kron(I2, X), kron(I2, X)) +
                kron(kron(I2, A), kron(I2, A)) + kron(kron(I2, Z), kron(I2, Z)))
const LEG_SWAP = swap_matrix(2)
const RP_FACTORS = vcat([kron(c, I2) for c in (X, A, Z)], [kron(I2, c) for c in (X, A, Z)])

__init__() = BLAS.set_num_threads(1)

"Checkerboard-rotated two-leg Heisenberg ladder in a uniform field h (equivalent to physical)."
function rotated_model(J::Rational, h::Rational)
    Jq, hq = Q(J), Q(h)
    o = -Jq * RUNG_EXCH + hq * (kron(Z, I2) + kron(I2, Z))
    return RingModel(4, HBOND, o;
        charge = [0, 1, 1, 0],
        modulus = 2,
        symmetries = [LEG_SWAP],
        reflection = Matrix{Int}(I, 4, 4),
        name = "two-leg Heisenberg ladder staggered field (Jperp=$Jq, h=$hq, rotated)")
end

"Exact reflection-positivity certificate -h_leg = sum_{a=1,2} (X_a^2 + A_a^2 + Z_a^2)."
ladder_rp(m::RingModel) = rp_certificate(m; factors = RP_FACTORS)

"Number of lowest Ritz levels kept per symmetry block of the L = 8 ring."
function howmany_8(label)
    return (label["charge"] == 0 && label["momentum"] == 0 &&
        get(label, "symmetries", [1]) == [1]) ? 24 : 12
end

"Pad coupled seed defects upward by DEFECT_PAD for cross-platform BLAS/Krylov replay stability."
function pad_seed(sb)
    return merge(sb, (; eps_s = sb.eps_s + DEFECT_PAD, eps_t = sb.eps_t + DEFECT_PAD))
end

"Canonical certified parameter points: (Jperp, h, beta0)."
const POINTS = [
    (Q(1 // 2), Q(3 // 1), Q(2 // 1)),
    (Q(1 // 2), Q(2 // 1), Q(9 // 4)),
    (Q(1 // 2), Q(3 // 2), Q(5 // 2)),
    (Q(1 // 1), Q(3 // 1), Q(7 // 4)),
    (Q(1 // 1), Q(2 // 1), Q(9 // 4)),
    (Q(1 // 1), Q(3 // 2), Q(9 // 4)),
    (Q(1 // 1), Q(1 // 1), Q(11 // 4)),
    (Q(2 // 1), Q(3 // 1), Q(7 // 4)),
    (Q(2 // 1), Q(2 // 1), Q(2 // 1)),
    (Q(2 // 1), Q(3 // 2), Q(2 // 1)),
    (Q(2 // 1), Q(1 // 1), Q(9 // 4)),
    (Q(2 // 1), Q(3 // 4), Q(5 // 2)),
]

function rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

function rat_str(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
end

stem(J::Rational, h::Rational) = "J$(rat_tag(J))_h$(rat_tag(h))"
cert_path(J::Rational, h::Rational) = joinpath(BASE, "results", "certificate_$(stem(J, h))_n4.json")
partial_rel(J::Rational, h::Rational) = "results/partial_$(stem(J, h))_L8.json"

"Produce all 12 coupled n0 = 4 Ritz certificates and write results/summary.json."
function produce()
    rows = Dict{String, Any}[]
    for (J, h, β0) in POINTS
        t0 = time()
        m = rotated_model(J, h)
        rp = ladder_rp(m)
        b4 = verified_ring_spectrum(m, N0)
        part8 = partial_ring_spectrum(m, 2 * N0; howmany = howmany_8)
        prel = partial_rel(J, h)
        pabs = joinpath(BASE, prel)
        write_partial_spectrum(pabs, part8)
        phash = sha256_file(pabs)
        sb = pad_seed(coupled_seed_bounds(m, N0, β0; small = b4, large = part8))
        path = cert_path(J, h)
        res = certify_point(path, m;
            n0 = N0, β0 = β0, rp = rp, seed = sb,
            params = Dict("Jperp" => rat_str(J), "h" => rat_str(h)),
            model_dir = BASE,
            record = Dict(
                "partial_spectrum_file" => prel,
                "partial_spectrum_sha256" => phash,
            ))
        dt = round(time() - t0; digits = 1)
        println("CERTIFIED Jperp=$(rat_str(J)), h=$(rat_str(h)): " *
            "gap >= $(res["interval_bound_decimal"]) " *
            "(chain > $(res["gap_lower_bound_decimal"])) ($dt s)")
        push!(rows, Dict{String, Any}(
            "Jperp" => rat_str(J),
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
            "results/certificate_J*_h*_n4.json; every even L >= 4 rungs (N >= 8 spins)",
        "points" => rows,
    )
    write_result(joinpath(BASE, "results", "summary.json"), summary)
    return summary
end

"Verify all 12 certificates (full = true replays fresh L = 8 sparse Rayleigh-Ritz solves)."
function check(; full::Bool = false)
    summary = JSON3.read(read(joinpath(BASE, "results", "summary.json"), String))
    length(summary["points"]) == length(POINTS) || error("summary point count mismatch")
    for (idx, (J, h, β0)) in enumerate(POINTS)
        t0 = time()
        m = rotated_model(J, h)
        rp = ladder_rp(m)
        path = cert_path(J, h)
        cert = read_result(path)
        prel = partial_rel(J, h)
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
            params = Dict("Jperp" => rat_str(J), "h" => rat_str(h)),
            model_dir = BASE,
            spectra = Dict(N0 => b4, 2 * N0 => part8))
        row = summary["points"][idx]
        row["Jperp"] == rat_str(J) && row["h"] == rat_str(h) || error("summary param mismatch")
        row["eps_s"] == cert["seed"]["eps_s"] || error("summary eps_s mismatch")
        row["eps_t"] == cert["seed"]["eps_t"] || error("summary eps_t mismatch")
        row["gap_lower_bound"] == cert["gap_lower_bound"] || error("summary chain mismatch")
        dt = round(time() - t0; digits = 1)
        mode = full ? "with fresh L=8 Ritz" : "(fast)"
        println("Jperp=$(rat_str(J)), h=$(rat_str(h)): verified $mode in $dt s")
    end
    println("all $(length(POINTS)) certificates and the summary verified")
    return true
end

export Q, N0, rotated_model, ladder_rp, POINTS, produce, check

end
