# Quantum spin-1/2 XYZ chain in a uniform longitudinal magnetic field on top of the shared core:
#     H_L = Σ_j (J_x X_j X_{j+1} + J_y Y_j Y_{j+1} + J_z Z_j Z_{j+1}) - h Σ_j Z_j
# in Pauli normalization (J_x <= 0, J_y >= 0, J_z <= 0, h > 0). In the physical Z basis, the bond
# is real and reflection positive without any basis change or internal cell reflection (F = I).
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational

const ROOT = dirname(@__DIR__)

"Seed length n₀ in sites (lengths count sites: the unit cell is one spin-1/2)."
const N0 = 8

# Real integer Pauli matrices: X, IY = iY (real antisymmetric, so Y⊗Y = -(IY⊗IY)), Z, and I₂.
const X = RationalBig[0 1; 1 0]
const IY = RationalBig[0 1; -1 0]
const Z = RationalBig[1 0; 0 -1]
const I2 = RationalBig[1 0; 0 1]

"""
Certified parameter points `(Jx, Jy, Jz, h) => β₀` at seed length `N0 = 8` (every even `L >= 8`).
All points sit at `(Jx, Jy) = (-1, 1/2)` with `Jz < 0` and `h > 0`, where the model is genuinely
anisotropic (no U(1) symmetry) and interacting (no free-fermion reduction).
"""
const SEEDS = [
    (-1 // 1, 1 // 2, -1 // 4, 3 // 2) => 17 // 8,
    (-1 // 1, 1 // 2, -1 // 4, 1 // 1) => 5 // 2,
    (-1 // 1, 1 // 2, -1 // 4, 3 // 4) => 25 // 8,
    (-1 // 1, 1 // 2, -1 // 2, 3 // 2) => 15 // 8,
    (-1 // 1, 1 // 2, -1 // 2, 1 // 1) => 2 // 1,
    (-1 // 1, 1 // 2, -1 // 2, 3 // 4) => 9 // 4,
    (-1 // 1, 1 // 2, -1 // 2, 1 // 2) => 23 // 8,
    (-1 // 1, 1 // 2, -1 // 1, 3 // 2) => 3 // 2,
    (-1 // 1, 1 // 2, -1 // 1, 1 // 1) => 13 // 8,
    (-1 // 1, 1 // 2, -1 // 1, 3 // 4) => 13 // 8,
    (-1 // 1, 1 // 2, -1 // 1, 1 // 2) => 7 // 4,
    (-1 // 1, 1 // 2, -1 // 1, 1 // 4) => 17 // 8,
]
const POINTS = first.(SEEDS)
const SEED_MAP = Dict(SEEDS)

function _rat_tag(q::Rational)
    s = denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
    return replace(s, "-" => "m")
end

"Path to the stored certificate JSON for `(Jx, Jy, Jz, h)`."
function certificate_path(Jx, Jy, Jz, h)
    t = "Jx$(_rat_tag(Jx))_Jy$(_rat_tag(Jy))_Jz$(_rat_tag(Jz))_h$(_rat_tag(h))"
    return joinpath(ROOT, "results", "certificate_$(t).json")
end
certificate_path(p::NTuple{4,Rational}) = certificate_path(p...)

"""
    xyz_bond(Jx, Jy, Jz)

Exact nearest-neighbor bond `J_x X⊗X + J_y Y⊗Y + J_z Z⊗Z = J_x X⊗X - J_y (iY)⊗(iY) + J_z Z⊗Z`.
"""
function xyz_bond(Jx, Jy, Jz)
    jx, jy, jz = RationalBig(Jx), RationalBig(Jy), RationalBig(Jz)
    return jx * kron(X, X) - jy * kron(IY, IY) + jz * kron(Z, Z)
end

"""
    xyz_model(Jx, Jy, Jz, h) -> RingModel

One-site periodic spin-1/2 XYZ chain in a uniform longitudinal field `-h Z`. Conserves Z₂ spin
parity (`charge = [0, 1]`, `modulus = 2`) and lattice reflection (`reflection = I₂`), so every
momentum block is built as a real symmetric matrix.
"""
function xyz_model(Jx, Jy, Jz, h)
    jx, jy, jz, hh = RationalBig(Jx), RationalBig(Jy), RationalBig(Jz), RationalBig(h)
    return RingModel(2, xyz_bond(jx, jy, jz), -hh * Z;
        charge = [0, 1], modulus = 2, reflection = I2,
        name = "spin-1/2 XYZ chain (Jx=$jx, Jy=$jy, Jz=$jz, h=$hh)")
end
xyz_model(p::NTuple{4,Rational}) = xyz_model(p...)

"""
    xyz_rp(Jx, Jy, Jz, h) -> RPCertificate

Exact real reflection-positivity certificate in the physical basis (F = I):
    -h_bond = (-J_x) X⊗X + J_y (iY)⊗(iY) + (-J_z) Z⊗Z
for `J_x <= 0`, `J_y >= 0`, `J_z <= 0`, with real symmetric on-site term `o = -h Z`.
"""
function xyz_rp(Jx, Jy, Jz, h)
    jx, jy, jz = RationalBig(Jx), RationalBig(Jy), RationalBig(Jz)
    jx <= 0 && jy >= 0 && jz <= 0 ||
        throw(ArgumentError("RP requires Jx <= 0, Jy >= 0, Jz <= 0; got ($jx, $jy, $jz)"))
    factors, weights = Matrix{RationalBig}[], RationalBig[]
    if jx < 0
        push!(factors, X); push!(weights, -jx)
    end
    if jy > 0
        push!(factors, IY); push!(weights, jy)
    end
    if jz < 0
        push!(factors, Z); push!(weights, -jz)
    end
    return rp_certificate(xyz_model(jx, jy, jz, h); factors, weights)
end
xyz_rp(p::NTuple{4,Rational}) = xyz_rp(p...)

"""
    point(Jx, Jy, Jz, h)

Keyword arguments for `GapCertificates.certify_point` and `check_point` at `(Jx, Jy, Jz, h)`.
"""
function point(Jx, Jy, Jz, h)
    p = (Rational{Int}(Jx), Rational{Int}(Jy), Rational{Int}(Jz), Rational{Int}(h))
    return (; n0 = N0, β0 = SEED_MAP[p],
        params = Dict("Jx" => p[1], "Jy" => p[2], "Jz" => p[3], "h" => p[4]),
        model_dir = ROOT, rp = xyz_rp(p))
end
point(p::NTuple{4,Rational}) = point(p...)
