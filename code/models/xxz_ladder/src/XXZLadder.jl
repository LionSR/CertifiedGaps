"""
    XXZLadder

Gap certificates for the periodic two-leg spin-1/2 XXZ ladder,

    H_L = sum_{j=1}^L sum_{a=1}^2 (S^x_{a,j} S^x_{a,j+1} + S^y_{a,j} S^y_{a,j+1}
                                   + Delta S^z_{a,j} S^z_{a,j+1})
        + Jperp sum_{j=1}^L (S^x_{1,j} S^x_{2,j} + S^y_{1,j} S^y_{2,j}
                             + Delta S^z_{1,j} S^z_{2,j}),

with Delta >= 0 and Jperp > 0 on a periodic ring of L rungs (N = 2L spin-1/2 sites, cell
dimension d = 4). Rotating every leg-2 spin uniformly by u = exp(i pi S^y) = 2 i S^y yields
exact reflected reflection positivity with internal cell reflection F = sigma^y otimes sigma^y
while preserving U(1) total S^z conservation, charge conjugation, leg exchange, and lattice
reflection.
"""
module XXZLadder

using CertifiedGaps, LinearAlgebra, JSON3
using CertifiedGaps.Results, CertifiedGaps.RingModels, CertifiedGaps.VerifiedSpectra
using CertifiedGaps.GapCertificates
using CertifiedGaps.Spins: exact_spin_half

const BASE = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{BigInt}
const SPIN = exact_spin_half(Q)
const X, A, Z, I2 = SPIN.x, SPIN.iy, SPIN.z, SPIN.id

__init__() = BLAS.set_num_threads(1)

"Anisotropic spin-1/2 XXZ exchange S^x S^x - A A + Delta S^z S^z (with A = i S^y real)."
xxz_exchange(Δ::Q) = kron(X, X) - kron(A, A) + Δ * kron(Z, Z)

"Leg bond between rung j and rung j+1 (invariant under uniform leg-2 rotation)."
function leg_bond(Δ::Q)
    leg1(c) = kron(kron(c, I2), kron(c, I2))
    leg2(c) = kron(kron(I2, c), kron(I2, c))
    return leg1(X) - leg1(A) + Δ * leg1(Z) + leg2(X) - leg2(A) + Δ * leg2(Z)
end

"Uniform rung frame unitary U_rung = I_2 otimes (2 i S^y) (real orthogonal)."
frame_unitary() = kron(I2, 2A)

"Internal cell reflection F = sigma^y otimes sigma^y = -4 A otimes A."
cell_reflection() = -4 * kron(A, A)

"Leg exchange symmetry in the rotated frame: U_rung * swap * U_rung^T."
leg_exchange() = frame_unitary() * swap_matrix(2) * transpose(frame_unitary())

"Physical two-leg XXZ ladder (used to check exact frame equivalence)."
function physical_model(Δ::Rational, J::Rational)
    Δq, Jq = Q(Δ), Q(J)
    return RingModel(4, leg_bond(Δq), Jq * xxz_exchange(Δq);
        charge = [1, 0, 0, -1],
        name = "two-leg spin-1/2 XXZ ladder (Delta=$Δq, Jperp=$Jq, physical)")
end

"""
    ladder_model(Δ, J) -> RingModel

Two-leg spin-1/2 XXZ ladder in the leg-rotated frame U = bigotimes_j (I_2 otimes 2A).
"""
function ladder_model(Δ::Rational, J::Rational)
    Δq, Jq = Q(Δ), Q(J)
    o = -Jq * (kron(X, X) + kron(A, A) + Δq * kron(Z, Z))
    return RingModel(4, leg_bond(Δq), o;
        charge = [0, 1, -1, 0],
        flip = cell_reflection(),
        symmetries = [leg_exchange()],
        reflection = Matrix{Int}(I, 4, 4),
        name = "two-leg spin-1/2 XXZ ladder (Delta=$Δq, Jperp=$Jq, leg-2 rotated)")
end

"""
    ladder_rp(model, Δ) -> RPCertificate

Exact reflected RP factorization -h = sum_alpha w_alpha C_alpha otimes (F C_alpha F) with
F = sigma^y otimes sigma^y and nonnegative rational weights (1, 1, Delta, 1, 1, Delta).
"""
function ladder_rp(m::RingModel, Δ::Rational)
    Δq = Q(Δ)
    Δq >= 0 || throw(ArgumentError("requires Delta >= 0, got $Δq"))
    if Δq == 0
        factors = vcat([kron(c, I2) for c in (X, A)], [kron(I2, c) for c in (X, A)])
        weights = Q[1, 1, 1, 1]
    else
        factors = vcat([kron(c, I2) for c in (X, A, Z)], [kron(I2, c) for c in (X, A, Z)])
        weights = Q[1, 1, Δq, 1, 1, Δq]
    end
    return rp_certificate(m; factors = factors, weights = weights, reflection = cell_reflection())
end

"Verify the exact algebraic frame equivalence between physical and rotated models."
function check_frame(Δ::Rational, J::Rational)
    U = exact_matrix(frame_unitary())
    is_frame_change(physical_model(Δ, J), ladder_model(Δ, J), transpose(U)) ||
        error("leg-2 rotation does not map physical XXZ ladder onto rotated model")
    U * exact_matrix(kron(Z, I2) + kron(I2, Z)) * transpose(U) ==
        exact_matrix(kron(Z, I2) - kron(I2, Z)) || error("charge frame identity fails")
    return true
end

"Canonical certified parameter points: (Delta, Jperp, n0, beta0)."
const POINTS = [
    (Q(0 // 1), Q(8 // 1), 4, Q(2 // 1)),
    (Q(0 // 1), Q(6 // 1), 4, Q(5 // 2)),
    (Q(0 // 1), Q(5 // 1), 4, Q(3 // 1)),
    (Q(0 // 1), Q(17 // 4), 4, Q(15 // 4)),
    (Q(1 // 2), Q(5 // 1), 4, Q(17 // 8)),
    (Q(1 // 2), Q(4 // 1), 4, Q(5 // 2)),
    (Q(1 // 2), Q(7 // 2), 4, Q(23 // 8)),
    (Q(1 // 2), Q(3 // 1), 4, Q(27 // 8)),
    (Q(2 // 1), Q(6 // 1), 4, Q(5 // 4)),
    (Q(2 // 1), Q(5 // 1), 4, Q(11 // 8)),
    (Q(2 // 1), Q(4 // 1), 4, Q(15 // 8)),
    (Q(2 // 1), Q(15 // 4), 4, Q(2 // 1)),
    (Q(3 // 1), Q(8 // 1), 4, Q(7 // 8)),
    (Q(3 // 1), Q(7 // 1), 4, Q(1 // 1)),
    (Q(3 // 1), Q(6 // 1), 4, Q(5 // 4)),
    (Q(3 // 1), Q(11 // 2), 4, Q(3 // 2)),
]

function rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

function rat_str(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"
end

function cert_path(Δ::Rational, J::Rational, n0::Int)
    return joinpath(BASE, "results", "certificate_D$(rat_tag(Δ))_J$(rat_tag(J))_n$(n0).json")
end

"Produce all 16 certified gap bounds and write results/summary.json."
function produce()
    rows = Dict{String, Any}[]
    for (Δ, J, n0, β0) in POINTS
        t0 = time()
        check_frame(Δ, J)
        m = ladder_model(Δ, J)
        rp = ladder_rp(m, Δ)
        path = cert_path(Δ, J, n0)
        res = certify_point(path, m;
            n0 = n0, β0 = β0, rp = rp,
            params = Dict("Delta" => rat_str(Δ), "Jperp" => rat_str(J)),
            model_dir = BASE)
        dt = round(time() - t0; digits = 1)
        println("CERTIFIED Delta=$(rat_str(Δ)), Jperp=$(rat_str(J)): " *
            "gap >= $(res["interval_bound_decimal"]) " *
            "(chain > $(res["gap_lower_bound_decimal"])) ($dt s)")
        push!(rows, Dict{String, Any}(
            "Delta" => rat_str(Δ),
            "Jperp" => rat_str(J),
            "n0" => n0,
            "beta0" => res["seed"]["beta0"],
            "eps_s" => res["seed"]["eps_s"],
            "eps_t" => res["seed"]["eps_t"],
            "interval_bound_decimal" => res["interval_bound_decimal"],
            "gap_lower_bound" => res["gap_lower_bound"],
            "gap_lower_bound_decimal" => res["gap_lower_bound_decimal"],
            "max_radius_n" => res["spectra"][string(n0)]["max_radius_decimal"],
            "max_radius_2n" => res["spectra"][string(2n0)]["max_radius_decimal"],
        ))
    end
    summary = Dict{String, Any}(
        "description" => "Complete verified n0 = 4 rung seeds and gap bounds of " *
            "results/certificate_D*_J*_n4.json; every even L >= 4 rungs (N >= 8 spins)",
        "points" => rows,
    )
    write_result(joinpath(BASE, "results", "summary.json"), summary)
    return summary
end

"Verify all 16 certificates (full = true replays all L = 4, 8 block eigensolves)."
function check(; full::Bool = false)
    summary = JSON3.read(read(joinpath(BASE, "results", "summary.json"), String))
    length(summary["points"]) == length(POINTS) || error("summary point count mismatch")
    for (idx, (Δ, J, n0, β0)) in enumerate(POINTS)
        t0 = time()
        check_frame(Δ, J)
        m = ladder_model(Δ, J)
        rp = ladder_rp(m, Δ)
        path = cert_path(Δ, J, n0)
        check_point(path, m;
            n0 = n0, β0 = β0, rp = rp,
            params = Dict("Delta" => rat_str(Δ), "Jperp" => rat_str(J)),
            model_dir = BASE, spectra = full)
        cert = read_result(path)
        row = summary["points"][idx]
        row["Delta"] == rat_str(Δ) && row["Jperp"] == rat_str(J) || error("summary param mismatch")
        row["eps_s"] == cert["seed"]["eps_s"] || error("summary eps_s mismatch")
        row["eps_t"] == cert["seed"]["eps_t"] || error("summary eps_t mismatch")
        row["gap_lower_bound"] == cert["gap_lower_bound"] || error("summary chain mismatch")
        dt = round(time() - t0; digits = 1)
        mode = full ? "with full L=$n0,$(2n0) replay" : "(fast)"
        println("Delta=$(rat_str(Δ)), Jperp=$(rat_str(J)): verified $mode in $dt s")
    end
    println("all $(length(POINTS)) certificates and the summary verified")
    return true
end

export Q, physical_model, ladder_model, ladder_rp, check_frame, POINTS, produce, check

end
