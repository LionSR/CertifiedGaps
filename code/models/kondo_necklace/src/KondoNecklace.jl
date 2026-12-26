"""
    KondoNecklace

Gap certificates for the periodic Kondo necklace: a spin-1/2 chain t_j with a local moment S_j on
every site,

    H_L = sum_j (t^x_j t^x_{j+1} + t^y_j t^y_{j+1} + D t^z_j t^z_{j+1}) + J sum_j S_j . t_j,

with D >= 0. A cell is t (x) S (dimension 4) and L counts cells. D = 0 is Doniach's model and D = 1
the SU(2) Kondo necklace. Only the chain spin couples cells, so H is reflection positive in the
physical frame with the cell reflection F = sigma^y (x) sigma^y, for every real J.

Two seed routes: complete verified spectra of 4 and 8 cells (n0 = 4), or the complete spectrum of
8 cells with an exact upper bound on the ground energy of 16 cells (n0 = 8, coupled seed).
"""
module KondoNecklace

using CertifiedGaps, LinearAlgebra, SHA
using CertifiedGaps.ExactArithmetic: RationalBig, exact_rational, parse_rational
using CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra, CertifiedGaps.RitzBounds
using CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.Seeds: coupled_seed_defects
using CertifiedGaps.Spins: exact_spin_half
using IntervalArithmetic: interval, sup
using Nemo: ZZ, matrix

include("TrialEnergy.jl")
using .TrialEnergy

const BASE = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{BigInt}
const SPIN = exact_spin_half(Q)
const X, A, Z, I2 = SPIN.x, SPIN.iy, SPIN.z, SPIN.id              # A = i S^y is real

"Certified points (D, J, n0, beta0)."
const POINTS = [
    (Q(0), Q(4), 4, Q(5 // 2)), (Q(0), Q(3), 4, Q(3)), (Q(0), Q(2), 4, Q(17 // 4)),
    (Q(0), Q(3 // 2), 4, Q(23 // 4)), (Q(0), Q(5 // 4), 8, Q(21 // 2)), (Q(0), Q(1), 8, Q(13)),
    (Q(0), Q(9 // 10), 8, Q(59 // 4)), (Q(0), Q(4 // 5), 8, Q(73 // 4)),
    (Q(1), Q(4), 4, Q(5 // 2)), (Q(1), Q(3), 4, Q(3)), (Q(1), Q(2), 4, Q(9 // 2)),
    (Q(1), Q(3 // 2), 8, Q(19 // 2)), (Q(1), Q(5 // 4), 8, Q(45 // 4)),
    (Q(1), Q(11 // 10), 8, Q(13)), (Q(1), Q(1), 8, Q(15)),
]

"Cell reflection F = sigma^y (x) sigma^y = -4 A (x) A; also reverses the charge."
cell_reflection() = -4 * kron(A, A)

"The physical Hamiltonian, with charge t^z + S^z; `RingModel` checks every symmetry exactly."
function necklace_model(D::Rational, J::Rational)
    chain(c) = kron(kron(c, I2), kron(c, I2))
    bond = chain(X) - chain(A) + Q(D) * chain(Z)
    kondo = Q(J) * (kron(X, X) - kron(A, A) + kron(Z, Z))
    return RingModel(4, bond, kondo; charge = [1, 0, 0, -1], flip = cell_reflection(),
        reflection = Matrix{Int}(I, 4, 4), name = "Kondo necklace (D=$(Q(D)), J=$(Q(J)))")
end

"Exact -h = sum_a w_a C_a (x) F C_a F with C = X, A, Z on the chain spin and weights 1, 1, D."
function necklace_rp(m::RingModel, D::Rational)
    D >= 0 || throw(ArgumentError("requires D >= 0, got $D"))
    parts = D == 0 ? [X, A] : [X, A, Z]
    return rp_certificate(m; factors = [kron(c, I2) for c in parts],
        weights = Q[1, 1, D][1:length(parts)], reflection = cell_reflection())
end

rat_str(q) = denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
tag(q) = replace(rat_str(q), "/" => "_")
params(D, J) = Dict("D" => rat_str(D), "J" => rat_str(J))
cert_path(D, J, n0) = joinpath(BASE, "results", "certificate_D$(tag(D))_J$(tag(J))_n$n0.json")
trial_path(D, J) = joinpath(BASE, "results", "trial_state_D$(tag(D))_J$(tag(J)).json.gz")

"""
Integer tensors of a stored trial state: per line position, `dims` = "l r" and, for each of the 4
local states, the l x r matrix as a string of integers in row-major order.
"""
function read_trial(path)
    integers(text) = parse.(Int, split(text))
    function site(s)
        l, r = integers(s["dims"])
        return [transpose(matrix(ZZ, reshape(integers(m), r, l))) for m in s["matrices"]]
    end
    return site.(read_result(path)["sites"])
end

"Exact upper bound on the 16-cell ground energy, as the one-level partial spectrum of the core."
function trial_level(D, J)
    tensors = read_trial(trial_path(D, J))
    length(tensors) == 16 || error("the trial state must have 16 cells")
    energy = energy_upper(tensors, RationalBig(D), RationalBig(J))
    up = Float64(energy)
    while RationalBig(up) < energy
        up = nextfloat(up)
    end
    label = Dict{String,Any}("dimension" => 1, "method" => "integer MPS", "seconds" => 0.0)
    return energy, [PartialBlock([up], 1, label)]
end

# Verified radii of LAPACK eigenpairs differ slightly between runs and platforms; the padding keeps
# a replay below the stored defects.
const PADDING = Q(1 // 10^9)
pad(seed) = merge(seed, (; eps_s = seed.eps_s + PADDING, eps_t = seed.eps_t + PADDING))

function make_seed(m, D, J, n0, β0)
    n0 == 4 && return pad(seed_bounds(m, 4, β0)), Dict{String,Any}()
    energy, large = trial_level(D, J)
    seed = coupled_seed_bounds(m, 8, β0; small = verified_ring_spectrum(m, 8), large)
    record = Dict{String,Any}("trial_state" => Dict{String,Any}(
        "file" => basename(trial_path(D, J)),
        "sha256" => bytes2hex(open(sha256, trial_path(D, J))), "energy_upper" => string(energy)))
    return pad(seed), record
end

"Certify one point and write its certificate."
function produce_point(D, J, n0, β0)
    m = necklace_model(D, J)
    seed, record = make_seed(m, D, J, n0, β0)
    cert = certify_point(cert_path(D, J, n0), m; n0, β0, rp = necklace_rp(m, D), seed, record,
        params = params(D, J), model_dir = BASE)
    println("CERTIFIED D=$(rat_str(D)) J=$(rat_str(J)): gap >= $(cert["interval_bound_decimal"]) ",
        "for even L >= $n0")
    flush(stdout)
    return cert
end

"Write results/summary.json from the stored certificates."
function write_summary()
    rows = [certificate_row(read_result(cert_path(D, J, n0))) for (D, J, n0, _) in POINTS]
    return write_result(joinpath(BASE, "results", "summary.json"), Dict{String,Any}(
        "description" => "Kondo necklace: seeds and gap bounds of " *
            "results/certificate_*.json; L counts cells",
        "points" => rows))
end

# Fast check of a coupled seed: recompute the 16-cell energy exactly, then the two defects from it
# and the stored enclosure of log Z_8 (which only `--full` recomputes).
function check_coupled(cert, D, J, β0)
    path = trial_path(D, J)
    record = cert["trial_state"]
    bytes2hex(open(sha256, path)) == record["sha256"] || error("$(basename(path)): hash mismatch")
    energy, large = trial_level(D, J)
    string(energy) == record["energy_upper"] || error("the stored trial energy is not reproduced")
    ends = parse_rational.(cert["log_partition"]["logZ_n0_beta0"])
    zn = interval(Float64(ends[1], RoundDown), Float64(ends[2], RoundUp))
    d = coupled_seed_defects(zn, log_partition_lower(large, β0), log_partition_lower(large, 2β0))
    sup(d.defect_s) <= parse_rational(cert["seed"]["eps_s"]) &&
        sup(d.defect_t) <= parse_rational(cert["seed"]["eps_t"]) ||
        error("the stored seed defects are too small")
    return large
end

"Check one stored certificate; `full` recomputes the spectra."
function check_one(D, J, n0, β0; full = false)
    m, path = necklace_model(D, J), cert_path(D, J, n0)
    large = n0 == 8 ? check_coupled(read_result(path), D, J, β0) : nothing
    spectra = !full ? false : n0 == 4 ? true : Dict(8 => verified_ring_spectrum(m, 8), 16 => large)
    check_point(path, m; n0, β0, rp = necklace_rp(m, D), params = params(D, J),
        model_dir = BASE, spectra)
    println("D=$(rat_str(D)) J=$(rat_str(J)): ok", full ? " (spectra recomputed)" : "")
    flush(stdout)
end

"Check all points and the summary."
function check(; full = false)
    foreach(p -> check_one(p...; full), POINTS)
    rows = read_result(joinpath(BASE, "results", "summary.json"))["points"]
    length(rows) == length(POINTS) || error("summary point count mismatch")
    for (row, (D, J, n0, _)) in zip(rows, POINTS)
        fresh = certificate_row(read_result(cert_path(D, J, n0)))
        all(string(row[k]) == string(v) for (k, v) in fresh) ||
            error("summary mismatch at D=$D J=$J")
    end
    println("all $(length(POINTS)) certificates and the summary verified")
end

end
