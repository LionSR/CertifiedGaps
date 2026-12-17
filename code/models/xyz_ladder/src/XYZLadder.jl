"""
    XYZLadder

Two-leg antiferromagnetic spin-1/2 XYZ ladder on a periodic ring of L two-spin rungs
(d = 4, N = 2L spins, leg couplings J_x, J_y, J_z ≥ 0, rung coupling J_⊥ > 0):

    H_L = Σ_{j=1}^L [ Σ_{ℓ=1}^2 (J_x S_{ℓ,j}^x S_{ℓ,j+1}^x
                                 + J_y S_{ℓ,j}^y S_{ℓ,j+1}^y
                                 + J_z S_{ℓ,j}^z S_{ℓ,j+1}^z)
                      + J_⊥ S_{1,j}·S_{2,j} ].

In the unrotated physical S^z basis (no frame change needed), with the real symmetric rung
involution F = (2i S^y) ⊗ (2i S^y) = −σ^y ⊗ σ^y (Fᵀ = F, F² = I, F o F = o), every bond
satisfies the exact rational reflected reflection-positivity identity:

    −h = Σ_{ℓ=1}^2 [ J_x S_ℓ^x ⊗ F S_ℓ^x F
                     + J_y (iS_ℓ^y) ⊗ F (iS_ℓ^y) F
                     + J_z S_ℓ^z ⊗ F S_ℓ^z F ].

Although J_x ≠ J_y breaks continuous U(1) spin rotation symmetry, the ladder retains exact
ℤ₂ spin-parity charge [0, 1, 1, 0] (mod 2), total spin flip X ⊗ X, leg exchange SWAP, and
trivial lattice reflection I, making every symmetry block real symmetric.
"""
module XYZLadder

using LinearAlgebra
using CertifiedGaps.RingModels: RingModel, rp_certificate, swap_matrix

export SX, ISY, SZ, ID2, ID4, F_RP, FLIP4, SWAP4, RUNG_DOT, JX_DEF, JY_DEF,
    SOURCES, POINTS, xyz_ladder, xyz_ladder_rp, point_path, physical_hamiltonian

const SX = Rational{BigInt}[0 1//2; 1//2 0]
const ISY = Rational{BigInt}[0 1//2; -1//2 0]
const SZ = Rational{BigInt}[1//2 0; 0 -1//2]
const ID2 = Matrix{Rational{BigInt}}(I, 2, 2)
const ID4 = Matrix{Rational{BigInt}}(I, 4, 4)

"Default leg couplings (J_x, J_y) = (1, 1/2) for the certified leaderboard family."
const JX_DEF = 1 // 1
const JY_DEF = 1 // 2

"Real symmetric rung involution F = (2i S^y) ⊗ (2i S^y) = −σ^y ⊗ σ^y."
const F_RP = kron(2 * ISY, 2 * ISY)

"Global spin-flip involution X ⊗ X preserving ℤ₂ parity."
const FLIP4 = kron(Rational{BigInt}[0 1; 1 0], Rational{BigInt}[0 1; 1 0])

"Leg-exchange involution swapping the two spins of a rung."
const SWAP4 = swap_matrix(2)

const _S1 = (kron(SX, ID2), kron(ISY, ID2), kron(SZ, ID2))
const _S2 = (kron(ID2, SX), kron(ID2, ISY), kron(ID2, SZ))

"Rung Heisenberg exchange S₁ · S₂ on a single two-spin rung."
const RUNG_DOT = kron(SX, SX) - kron(ISY, ISY) + kron(SZ, SZ)

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/XYZLadder.jl", "certify.jl", "check.jl"))

"""
    xyz_ladder(Jx, Jy, Jz, Jperp) -> RingModel

Physical-basis exact rational `RingModel` of the two-leg spin-1/2 XYZ ladder at leg couplings
`(Jx, Jy, Jz)` and isotropic rung coupling `Jperp` (one rung per cell), with conserved ℤ₂
spin-parity charge `[0, 1, 1, 0]` (`modulus = 2`), on-site symmetries `FLIP4` and `SWAP4`,
and trivial lattice reflection `ID4`.
"""
function xyz_ladder(Jx, Jy, Jz, Jperp)
    Jxq, Jyq, Jzq, Jpq = Rational{BigInt}.((Jx, Jy, Jz, Jperp))
    h = Jxq * (kron(_S1[1], _S1[1]) + kron(_S2[1], _S2[1])) -
        Jyq * (kron(_S1[2], _S1[2]) + kron(_S2[2], _S2[2])) +
        Jzq * (kron(_S1[3], _S1[3]) + kron(_S2[3], _S2[3]))
    o = Jpq * RUNG_DOT
    RingModel(4, h, o; charge = [0, 1, 1, 0], modulus = 2,
        symmetries = [FLIP4, SWAP4], reflection = ID4,
        name = "Two-leg spin-1/2 XYZ ladder (Jx = $Jx, Jy = $Jy, Jz = $Jz, Jperp = $Jperp)")
end
xyz_ladder(Jz, Jperp) = xyz_ladder(JX_DEF, JY_DEF, Jz, Jperp)

"""
    xyz_ladder_rp(model, Jx, Jy, Jz) -> RPCertificate

Exact rational reflected reflection-positivity certificate of `xyz_ladder(Jx, Jy, Jz, Jperp)`
for any rational `Jx, Jy, Jz ≥ 0`, with internal rung reflection `F_RP = (2i S^y) ⊗ (2i S^y)`.
"""
function xyz_ladder_rp(model::RingModel, Jx, Jy, Jz)
    Js = Rational{BigInt}.((Jx, Jy, Jz))
    all(>=(0), Js) || throw(ArgumentError("Jx, Jy, Jz ≥ 0 required for reflection positivity"))
    factors = Matrix{Rational{BigInt}}[]
    weights = Rational{BigInt}[]
    for (k, Jk) in enumerate(Js)
        if Jk > 0
            push!(factors, _S1[k], _S2[k])
            push!(weights, Jk, Jk)
        end
    end
    rp_certificate(model; factors, weights, reflection = F_RP)
end
xyz_ladder_rp(model::RingModel, Jz) = xyz_ladder_rp(model, JX_DEF, JY_DEF, Jz)

_rat_tag(q) = "$(numerator(q))_$(denominator(q))"
_tag(Jz, Jperp) = "Jz$(_rat_tag(Jz))_Jp$(_rat_tag(Jperp))"

"Certificate path results/certificate_Jz<n>_<d>_Jp<n>_<d>.json (at fixed Jx = 1, Jy = 1/2)."
point_path(root, Jz, Jperp) = joinpath(root, "results", "certificate_$(_tag(Jz, Jperp)).json")

"""
    physical_hamiltonian(Jx, Jy, Jz, Jperp, L) -> Matrix{Float64}

Dense physical-basis Hamiltonian on an L-rung periodic ring (N = 2L spins, dimension 4^L),
built directly from 2-spin Pauli operators for independent small-ring spectral tests.
"""
function physical_hamiltonian(Jx, Jy, Jz, Jperp, L::Integer)
    sx = Float64[0 0.5; 0.5 0]
    sy = ComplexF64[0 -0.5im; 0.5im 0]
    sz = Float64[0.5 0; 0 -0.5]
    n = 2L
    N = 1 << n
    H = zeros(ComplexF64, N, N)
    function add_xyz!(i, j, cx, cy, cz)
        for (S, c) in ((sx, cx), (sy, cy), (sz, cz))
            c == 0 && continue
            ops = [k == i || k == j ? S : Matrix{ComplexF64}(I, 2, 2) for k in 1:n]
            H .+= c .* foldl(kron, ops)
        end
    end
    for r in 0:(L-1)
        rn = mod(r + 1, L)
        a, b = 2r + 1, 2r + 2
        an, bn = 2rn + 1, 2rn + 2
        add_xyz!(a, b, Float64(Jperp), Float64(Jperp), Float64(Jperp))
        add_xyz!(a, an, Float64(Jx), Float64(Jy), Float64(Jz))
        add_xyz!(b, bn, Float64(Jx), Float64(Jy), Float64(Jz))
    end
    return real(H)
end
physical_hamiltonian(Jz, Jperp, L::Integer) =
    physical_hamiltonian(JX_DEF, JY_DEF, Jz, Jperp, L)

end
