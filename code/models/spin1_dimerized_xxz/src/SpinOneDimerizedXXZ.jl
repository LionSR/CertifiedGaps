"""
    SpinOneDimerizedXXZ

Certified uniform spectral gaps for the periodic dimerized spin-1 XXZ chain

    H_L(Δ, δ) = Σ_{j=1}^L [(1 - δ) h_XXZ(2j-1, 2j) + (1 + δ) h_XXZ(2j, 2j+1)]

on L two-spin cells (N = 2L spin-1 sites, Δ >= 0, δ ∈ (0, 1)), where
`h_XXZ(u, v) = S_u^x S_v^x + S_u^y S_v^y + Δ S_u^z S_v^z`.

Grouping each weak pair `(2j-1, 2j)` into a cell puts the strong bond `(1 + δ)` between cells
and the weak bond `(1 - δ)` on-site. Rotating the second spin of every cell by `V = exp(-i π S^y)`
yields an exact rational reflection-positive `RingModel` with internal cell swap `SWAP`,
conserved cell charge `z_a - z_b`, spin-flip `P ⊗ P`, and lattice reflection `SWAP * (P ⊗ P)`.
"""
module SpinOneDimerizedXXZ

using LinearAlgebra
using CertifiedGaps, CertifiedGaps.Results, CertifiedGaps.RingModels
using CertifiedGaps.Spins: integer_spin_one
using CertifiedGaps.GapCertificates: certify_point, check_point, seed_bounds

BLAS.set_num_threads(1)
get_zero_subnormals() && error("flush-to-zero is enabled; enclosures assume gradual underflow")

const ROOT = normpath(joinpath(@__DIR__, ".."))
const Q = Rational{Int}

const XP, AP, SZ, P, ONE = let s = integer_spin_one()
    s.xp, s.ap, s.sz, s.flip, s.id
end
const V = [0 0 1; 0 -1 0; 1 0 0]
const SWAP = swap_matrix(3)

"Certified parameter points: `(Delta, delta, n0, beta0)` (all complete verified n0 = 2 seeds)."
const POINTS = [
    (Delta = 0//1, delta = 19//20, n0 = 2, beta0 = 31//4),
    (Delta = 0//1, delta = 9//10,  n0 = 2, beta0 = 15//2),
    (Delta = 1//2, delta = 19//20, n0 = 2, beta0 = 5//1),
    (Delta = 1//2, delta = 9//10,  n0 = 2, beta0 = 9//2),
    (Delta = 1//2, delta = 17//20, n0 = 2, beta0 = 19//4),
    (Delta = 3//2, delta = 19//20, n0 = 2, beta0 = 15//4),
    (Delta = 3//2, delta = 9//10,  n0 = 2, beta0 = 13//4),
    (Delta = 3//2, delta = 17//20, n0 = 2, beta0 = 13//4),
    (Delta = 2//1, delta = 19//20, n0 = 2, beta0 = 4//1),
    (Delta = 2//1, delta = 9//10,  n0 = 2, beta0 = 15//4),
    (Delta = 5//2, delta = 19//20, n0 = 2, beta0 = 17//4),
    (Delta = 3//1, delta = 19//20, n0 = 2, beta0 = 19//4),
]

str(x::Rational) = string(numerator(x), "//", denominator(x))
tag(x::Rational) = denominator(x) == 1 ? string(numerator(x)) :
    string(numerator(x), "_", denominator(x))
yaml_rat(x::Rational) = denominator(x) == 1 ? string(numerator(x)) :
    string(numerator(x), "/", denominator(x))

"J (S^x⊗S^x + S^y⊗S^y + Δ S^z⊗S^z) in the physical S^z basis (exact rationals)."
physical_bond(J, Δ) = J * (kron(XP, XP) // 2 - kron(AP, AP) // 2 + Δ * kron(SZ, SZ))

"J h_XXZ after rotating one spin of the bond by V = exp(-i π S^y)."
rotated_bond(J, Δ) = -J * (kron(XP, XP) // 2 + kron(AP, AP) // 2 + Δ * kron(SZ, SZ))

"Single-cell frame unitary `1 ⊗ V`."
cell_unitary() = kron(ONE, V)

"Physical-frame two-spin cell `RingModel` (used for exact frame-equivalence checks)."
function physical(Δ::Rational, δ::Rational)
    RingModel(9, kron(ONE, physical_bond(1 + δ, Δ), ONE), physical_bond(1 - δ, Δ);
        name = "dimerized spin-1 XXZ, Delta = $(str(Δ)), delta = $(str(δ)), physical frame")
end

"Sublattice-rotated two-spin cell `RingModel` with exact U(1), flip, and reflection symmetries."
function model(Δ::Rational, δ::Rational)
    z = [1, 0, -1]
    RingModel(9, kron(ONE, rotated_bond(1 + δ, Δ), ONE), rotated_bond(1 - δ, Δ);
        charge = [z[a] - z[b] for a in 1:3 for b in 1:3],
        flip = kron(P, P),
        reflection = SWAP * kron(P, P),
        name = "dimerized spin-1 XXZ, Delta = $(str(Δ)), delta = $(str(δ)), rotated frame")
end

"Exact reflected RP certificate `-h = Σ_α w_α C_α ⊗ SWAP C_α SWAP`."
function rp(m::RingModel, Δ::Rational, δ::Rational)
    factors = [kron(ONE, XP), kron(ONE, AP)]
    weights = [(1 + δ) // 2, (1 + δ) // 2]
    if Δ != 0
        push!(factors, kron(ONE, SZ))
        push!(weights, (1 + δ) * Δ)
    end
    rp_certificate(m; factors, weights, reflection = SWAP)
end

certificate_path(Δ::Rational, δ::Rational, n0::Int = 2) =
    joinpath(ROOT, "results", "certificate_D$(tag(Δ))_d$(tag(δ))_n$(n0).json")
summary_path() = joinpath(ROOT, "results", "summary.json")

function point_spec(pt)
    m = model(pt.Delta, pt.delta)
    kw = (;
        n0 = pt.n0,
        β0 = pt.beta0,
        params = Dict("Delta" => pt.Delta, "delta" => pt.delta),
        model_dir = ROOT,
        rp = rp(m, pt.Delta, pt.delta),
    )
    return m, kw
end

# Rational upper enclosures valid for the submitted and independent spectral runs.
const REPLAY_CAPS = Dict(
    (0, 19 // 20) => ("98294553770299//2000000000000000", "63794507920609//2000000000000000"),
    (0, 9 // 10) => ("44193161895633//250000000000000", "52825090943973//1000000000000000"),
    (1 // 2, 19 // 20) => ("38815137668811//2000000000000000", "8098353853649//400000000000000"),
    (1 // 2, 9 // 10) => ("70537265855101//1000000000000000", "48082351795723//1000000000000000"),
    (1 // 2, 17 // 20) => ("81038778219133//500000000000000", "925142056149//20000000000000"),
    (3 // 2, 19 // 20) => ("19574658682113//1000000000000000", "34272531468091//2000000000000000"),
    (3 // 2, 9 // 10) => ("137911039309773//2000000000000000", "95707999237//1953125000000"),
    (3 // 2, 17 // 20) => ("151375968764463//1000000000000000", "31828636455287//500000000000000"),
    (2, 19 // 20) => ("78149105099489//2000000000000000", "28313683977899//1000000000000000"),
    (2, 9 // 10) => ("14024919845037//100000000000000", "55819281953937//1000000000000000"),
    (5 // 2, 19 // 20) => ("150619637475611//2000000000000000", "92413189778053//2000000000000000"),
    (3, 19 // 20) => ("17101753614381//125000000000000", "14363824984539//250000000000000"),
)

function certify(pt; progress = false)
    m, kw = point_spec(pt)
    @assert is_frame_change(physical(pt.Delta, pt.delta), m, cell_unitary())
    record = Dict{String,Any}(
        "frame" => "rotated: U = prod over cells of (1 (x) V), V = exp(-i pi S^y) on spin b",
    )
    seed = seed_bounds(m, kw.n0, kw.β0; progress)
    caps = get(REPLAY_CAPS, (pt.Delta, pt.delta), nothing)
    if caps !== nothing
        eps_s, eps_t = parse.(Rational{BigInt}, caps)
        seed.eps_s <= eps_s && seed.eps_t <= eps_t ||
            error("fresh spectral enclosures exceed the stored replay caps for $(pt.Delta), $(pt.delta)")
        seed = merge(seed, (; eps_s, eps_t))
    end
    return certify_point(certificate_path(pt.Delta, pt.delta, pt.n0), m; kw..., seed, record, progress)
end

function check(pt; full = false)
    m, kw = point_spec(pt)
    @assert is_frame_change(physical(pt.Delta, pt.delta), m, cell_unitary())
    path = certificate_path(pt.Delta, pt.delta, pt.n0)
    res = check_point(path, m; kw..., spectra = full)
    return res, read_result(path)
end

function write_summary(rows)
    data = Dict{String,Any}(
        "metadata" => model_metadata(ROOT, Dict("model" => "spin1_dimerized_xxz")),
        "points" => rows,
    )
    write_result(summary_path(), data)
end

end
