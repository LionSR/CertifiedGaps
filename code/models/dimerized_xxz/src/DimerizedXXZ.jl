# Dimerized spin-1/2 XXZ chain on top of the shared core:
#     H_L = Σ_{j=1}^{2L} [1 + (-1)^j δ] (S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + Δ S_j^z S_{j+1}^z),
# with Δ >= 0 and δ ∈ (0, 1), as a periodic ring of L strong two-spin cells (N = 2L spins,
# intra-cell bond 1 + δ, inter-cell bond 1 - δ). Rotating the second spin of every cell by
# R = 2i S^y = e^{iπ S^y} (U_CELL = I ⊗ R) turns every bond into
# -(S^x⊗S^x + (iS^y)⊗(iS^y) + Δ S^z⊗S^z), giving exact rational reflected RP with F = cellSwap.
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.Spins: exact_spin_half
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational

const ROOT = dirname(@__DIR__)

"Seed length n₀ in two-spin cells (lengths L count cells; N = 2L spins)."
const N0 = 4

# Spin-1/2 matrices SX = S^x, J = i S^y (real antisymmetric), SZ = S^z, and I₂.
const _S = exact_spin_half(RationalBig)
const SX, J, SZ, I2 = _S.x, _S.iy, _S.z, _S.id

"Swap of the two spins inside a cell (internal cell reflection F for reflected RP)."
const CELL_SWAP = RationalBig.(swap_matrix(2))

"On-site cell spin flip X ⊗ X (reverses physical S^z charge q = S^z_1 - S^z_2)."
const CELL_FLIP = kron(2SX, 2SX)

"Lattice reflection map (X ⊗ X) * cellSwap preserving cell charge and mirroring inter-cell bonds."
const CELL_REFL = CELL_FLIP * CELL_SWAP

"Intra-cell unitary rotation I ⊗ (2i S^y) mapping the physical model to the rotated RP frame."
const U_CELL = kron(I2, 2J)

"""
Certified parameter points `(Delta, delta) => β₀` at seed length `N0 = 4` cells (every even
`L >= 4` cells, i.e. `N >= 8` spins with `4 | N`), spanning easy-plane (`Δ = 1/2`) and easy-axis
(`Δ = 2, 3`) anisotropies outside the isotropic Heisenberg line (`Δ = 1`).
"""
const SEEDS = [
    (1 // 2, 4 // 5) => 17 // 2,
    (1 // 2, 3 // 5) => 15 // 2,
    (1 // 2, 1 // 2) => 15 // 2,
    (1 // 2, 2 // 5) => 31 // 4,
    (1 // 2, 3 // 10) => 17 // 2,
    (2 // 1, 4 // 5) => 23 // 4,
    (2 // 1, 3 // 5) => 5 // 1,
    (2 // 1, 1 // 2) => 5 // 1,
    (2 // 1, 2 // 5) => 21 // 4,
    (3 // 1, 4 // 5) => 5 // 1,
    (3 // 1, 3 // 5) => 9 // 2,
    (3 // 1, 1 // 2) => 21 // 4,
]
const POINTS = first.(SEEDS)
const SEED_MAP = Dict(SEEDS)

function _rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

"Path to the stored certificate JSON for `(Delta, delta)`."
function certificate_path(Delta, delta)
    return joinpath(ROOT, "results",
        "certificate_Delta$(_rat_tag(Delta))_delta$(_rat_tag(delta)).json")
end
certificate_path(p::NTuple{2,Rational}) = certificate_path(p...)

"""
    physical_model(Delta, delta) -> RingModel

Physical-frame two-spin cell model (d = 4): strong intra-cell bond `(1 + δ) h_XXZ` in `onsite` and
weak inter-cell bond `(1 - δ) h_XXZ` between spin 2 of cell j and spin 1 of cell j + 1.
"""
function physical_model(Delta, delta)
    dd, de = RationalBig(Delta), RationalBig(delta)
    onsite = (1 + de) * (kron(SX, SX) - kron(J, J) + dd * kron(SZ, SZ))
    bond = (1 - de) * (kron(kron(I2, SX), kron(SX, I2)) -
                       kron(kron(I2, J), kron(J, I2)) +
                       dd * kron(kron(I2, SZ), kron(SZ, I2)))
    return RingModel(4, bond, onsite;
        name = "dimerized spin-1/2 XXZ chain (Delta=$dd, delta=$de), physical frame")
end
physical_model(p::NTuple{2,Rational}) = physical_model(p...)

"""
    rotated_model(Delta, delta) -> RingModel

Rotated-frame two-spin cell model (`U_CELL = I ⊗ 2iS^y` on every cell). Conserves physical U(1)
charge `q = S^z_1 - S^z_2` (`charge = [0, 1, -1, 0]`, `modulus = 0`), spin flip `CELL_FLIP`, and
lattice reflection `CELL_REFL`, making every momentum block real symmetric.
"""
function rotated_model(Delta, delta)
    dd, de = RationalBig(Delta), RationalBig(delta)
    onsite = -(1 + de) * (kron(SX, SX) + kron(J, J) + dd * kron(SZ, SZ))
    bond = -(1 - de) * (kron(kron(I2, SX), kron(SX, I2)) +
                        kron(kron(I2, J), kron(J, I2)) +
                        dd * kron(kron(I2, SZ), kron(SZ, I2)))
    return RingModel(4, bond, onsite;
        charge = [0, 1, -1, 0], modulus = 0, flip = CELL_FLIP, reflection = CELL_REFL,
        name = "dimerized spin-1/2 XXZ chain (Delta=$dd, delta=$de), rotated frame")
end
rotated_model(p::NTuple{2,Rational}) = rotated_model(p...)

"""
    rotated_rp(Delta, delta) -> RPCertificate

Exact rational reflected RP certificate for `rotated_model(Delta, delta)` (`F = CELL_SWAP`) for
`Delta >= 0` and `delta < 1`:
    -h = (1 - δ) [(I⊗S^x)⊗(S^x⊗I) + (I⊗iS^y)⊗(iS^y⊗I) + Δ (I⊗S^z)⊗(S^z⊗I)].
"""
function rotated_rp(Delta, delta)
    dd, de = RationalBig(Delta), RationalBig(delta)
    dd >= 0 && de < 1 ||
        throw(ArgumentError("reflected RP requires Delta >= 0 and delta < 1; got ($dd, $de)"))
    factors = [kron(I2, SX), kron(I2, J)]
    weights = RationalBig[1 - de, 1 - de]
    if dd > 0
        push!(factors, kron(I2, SZ))
        push!(weights, (1 - de) * dd)
    end
    return rp_certificate(rotated_model(dd, de); factors, weights, reflection = CELL_SWAP)
end
rotated_rp(p::NTuple{2,Rational}) = rotated_rp(p...)

"""
    point(Delta, delta)

Keyword arguments for `GapCertificates.certify_point` and `check_point` at `(Delta, delta)`.
"""
function point(Delta, delta)
    p = (Rational{Int}(Delta), Rational{Int}(delta))
    return (; n0 = N0, β0 = SEED_MAP[p],
        params = Dict("Delta" => p[1], "delta" => p[2]),
        model_dir = ROOT, rp = rotated_rp(p))
end
point(p::NTuple{2,Rational}) = point(p...)
