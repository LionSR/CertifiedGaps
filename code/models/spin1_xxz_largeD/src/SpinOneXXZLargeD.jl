"""
    SpinOneXXZLargeD

Coupled half-length gap certificates for the periodic spin-1 XXZ chain with single-ion anisotropy,

    H_L = sum_{j=1}^L (S^x_j S^x_{j+1} + S^y_j S^y_{j+1} + Delta S^z_j S^z_{j+1})
        + D sum_{j=1}^L (S^z_j)^2,

for Delta >= 0 and D > 0 on a periodic ring of L spin-1 sites (d = 3). Computation uses the
exact S^z eigenbasis of `Spins.integer_spin_one()` (with U(1) charge S^z, spin flip, lattice
reflection, and reflected RP with R = antidiag(1, -1, 1)), verified against the Cartesian basis
`SpinOne.S` of Lean 4 via exact Gaussian-integer frame identities (`cartesian_frame`).
"""
module SpinOneXXZLargeD

using CertifiedGaps, LinearAlgebra, JSON3
using CertifiedGaps.Results, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.RitzBounds, CertifiedGaps.GapCertificates
using CertifiedGaps.Spins: integer_spin_one

const BASE = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{BigInt}
const SPIN = integer_spin_one()
const RP_REFLECTION = [0 0 1; 0 -1 0; 1 0 0]
const N0 = 6
const CHARGES_12 = 0:3
const DEFECT_PAD = Q(1 // 10^8)

__init__() = BLAS.set_num_threads(1)

"Spin-1 XXZ-D chain in the exact S^z eigenbasis (+1, 0, -1)."
function ring_model(Δ::Rational, D::Rational)
    Δq, Dq = Q(Δ), Q(D)
    h = Δq * kron(SPIN.sz, SPIN.sz) + (kron(SPIN.xp, SPIN.xp) - kron(SPIN.ap, SPIN.ap)) // 2
    o = Dq * SPIN.sz^2
    return RingModel(3, h, o;
        charge = [1, 0, -1],
        flip = SPIN.flip,
        reflection = SPIN.id,
        name = "spin-1 XXZ-D chain in Sz basis (Delta=$Δq, D=$Dq)")
end

"Exact reflected RP certificate -h = sum w_a C_a otimes R C_a R with R = antidiag(1, -1, 1)."
function rp_data(m::RingModel, Δ::Rational)
    Δq = Q(Δ)
    Δq >= 0 || throw(ArgumentError("requires Delta >= 0, got $Δq"))
    if Δq == 0
        return rp_certificate(m;
            factors = [SPIN.xp, SPIN.ap],
            weights = Q[1 // 2, 1 // 2],
            reflection = RP_REFLECTION)
    else
        return rp_certificate(m;
            factors = [SPIN.sz, SPIN.xp, SPIN.ap],
            weights = Q[Δq, 1 // 2, 1 // 2],
            reflection = RP_REFLECTION)
    end
end

"""
    cartesian_frame() -> (; W, norms)

Exact Gaussian-integer change of frame from the Cartesian basis (|x>, |y>, |z>) of Lean 4
(`SpinOne.S`) to the S^z basis (+1, 0, -1) used here (identical to `spin1_largeD`).
"""
function cartesian_frame()
    ε(a, b, c) = (a - b) * (b - c) * (c - a) ÷ 2
    S = [Complex{Int}[-im * ε(α, a, b) for a in 1:3, b in 1:3] for α in 1:3]
    W = Complex{Int}[-im 0 im; 1 0 1; 0 im 0]
    norms = [2, 1, 2]
    N = [i == j ? norms[i] : 0 for i in 1:3, j in 1:3]
    W' * W == N || error("frame orthogonality failed")
    W' * S[1] * W == SPIN.xp || error("Sx frame identity failed")
    W' * (im * S[2]) * W == SPIN.ap || error("iSy frame identity failed")
    W' * S[3] * W == N * SPIN.sz || error("Sz frame identity failed")
    W' * S[3]^2 * W == N * SPIN.sz^2 || error("Sz^2 frame identity failed")
    return (; W, norms)
end

"Number of lowest Ritz levels kept per symmetry block of the L = 12 ring."
function howmany_12(label)
    q = label["charge"]
    return q == 0 ? 20 : (q == 1 ? 12 : 6)
end

"Pad coupled seed defects upward by DEFECT_PAD for cross-platform BLAS/Krylov replay stability."
function pad_seed(sb)
    return merge(sb, (; eps_s = sb.eps_s + DEFECT_PAD, eps_t = sb.eps_t + DEFECT_PAD))
end

"Canonical certified parameter points: (Delta, D, beta0)."
const POINTS = [
    (Q(0 // 1), Q(6 // 1), Q(13 // 8)),
    (Q(0 // 1), Q(5 // 1), Q(15 // 8)),
    (Q(0 // 1), Q(4 // 1), Q(19 // 8)),
    (Q(0 // 1), Q(15 // 4), Q(21 // 8)),
    (Q(1 // 2), Q(6 // 1), Q(13 // 8)),
    (Q(1 // 2), Q(5 // 1), Q(15 // 8)),
    (Q(1 // 2), Q(9 // 2), Q(2 // 1)),
    (Q(1 // 2), Q(4 // 1), Q(19 // 8)),
    (Q(2 // 1), Q(6 // 1), Q(3 // 2)),
    (Q(2 // 1), Q(5 // 1), Q(7 // 4)),
    (Q(2 // 1), Q(9 // 2), Q(2 // 1)),
    (Q(2 // 1), Q(17 // 4), Q(9 // 4)),
    (Q(3 // 1), Q(7 // 1), Q(11 // 8)),
    (Q(3 // 1), Q(6 // 1), Q(3 // 2)),
    (Q(3 // 1), Q(5 // 1), Q(7 // 4)),
    (Q(3 // 1), Q(19 // 4), Q(15 // 8)),
]

function rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

function rat_str(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
end

stem(Δ::Rational, D::Rational) = "Delta$(rat_tag(Δ))_D$(rat_tag(D))"
cert_path(Δ::Rational, D::Rational) = joinpath(BASE, "results", "certificate_$(stem(Δ, D))_n6.json")
partial_rel(Δ::Rational, D::Rational) = "results/partial_$(stem(Δ, D))_L12.json"

"Produce all 16 coupled n0 = 6 Ritz certificates and write results/summary.json."
function produce()
    cartesian_frame()
    rows = Dict{String, Any}[]
    for (Δ, D, β0) in POINTS
        t0 = time()
        m = ring_model(Δ, D)
        rp = rp_data(m, Δ)
        b6 = verified_ring_spectrum(m, N0)
        part12 = partial_ring_spectrum(m, 2 * N0; charges = CHARGES_12, howmany = howmany_12)
        prel = partial_rel(Δ, D)
        pabs = joinpath(BASE, prel)
        write_partial_spectrum(pabs, part12)
        phash = sha256_file(pabs)
        sb = pad_seed(coupled_seed_bounds(m, N0, β0; small = b6, large = part12))
        path = cert_path(Δ, D)
        res = certify_point(path, m;
            n0 = N0, β0 = β0, rp = rp, seed = sb,
            params = Dict("Delta" => rat_str(Δ), "D" => rat_str(D)),
            model_dir = BASE,
            record = Dict(
                "partial_spectrum_file" => prel,
                "partial_spectrum_sha256" => phash,
            ))
        dt = round(time() - t0; digits = 1)
        println("CERTIFIED Delta=$(rat_str(Δ)), D=$(rat_str(D)): " *
            "gap >= $(res["interval_bound_decimal"]) " *
            "(chain > $(res["gap_lower_bound_decimal"])) ($dt s)")
        push!(rows, Dict{String, Any}(
            "Delta" => rat_str(Δ),
            "D" => rat_str(D),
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
        "description" => "Coupled n0 = 6 site seeds and gap bounds of " *
            "results/certificate_Delta*_D*_n6.json; every even L >= 6 sites",
        "points" => rows,
    )
    write_result(joinpath(BASE, "results", "summary.json"), summary)
    return summary
end

"Verify all 16 certificates (full = true replays fresh L = 12 sparse Rayleigh-Ritz solves)."
function check(; full::Bool = false)
    cartesian_frame()
    summary = JSON3.read(read(joinpath(BASE, "results", "summary.json"), String))
    length(summary["points"]) == length(POINTS) || error("summary point count mismatch")
    for (idx, (Δ, D, β0)) in enumerate(POINTS)
        t0 = time()
        m = ring_model(Δ, D)
        rp = rp_data(m, Δ)
        path = cert_path(Δ, D)
        cert = read_result(path)
        prel = partial_rel(Δ, D)
        pabs = joinpath(BASE, prel)
        cert["partial_spectrum_file"] == prel || error("partial_spectrum_file mismatch")
        sha256_file(pabs) == cert["partial_spectrum_sha256"] ||
            error("partial_spectrum_sha256 mismatch for $prel")
        b6 = verified_ring_spectrum(m, N0)
        part12 = full ?
            partial_ring_spectrum(m, 2 * N0; charges = CHARGES_12, howmany = howmany_12) :
            read_partial_spectrum(pabs)
        check_point(path, m;
            n0 = N0, β0 = β0, rp = rp,
            params = Dict("Delta" => rat_str(Δ), "D" => rat_str(D)),
            model_dir = BASE,
            spectra = Dict(N0 => b6, 2 * N0 => part12))
        row = summary["points"][idx]
        row["Delta"] == rat_str(Δ) && row["D"] == rat_str(D) || error("summary param mismatch")
        row["eps_s"] == cert["seed"]["eps_s"] || error("summary eps_s mismatch")
        row["eps_t"] == cert["seed"]["eps_t"] || error("summary eps_t mismatch")
        row["gap_lower_bound"] == cert["gap_lower_bound"] || error("summary chain mismatch")
        dt = round(time() - t0; digits = 1)
        mode = full ? "with fresh L=12 Ritz" : "(fast)"
        println("Delta=$(rat_str(Δ)), D=$(rat_str(D)): verified $mode in $dt s")
    end
    println("all $(length(POINTS)) certificates and the summary verified")
    return true
end

export Q, N0, ring_model, rp_data, cartesian_frame, POINTS, produce, check

end
