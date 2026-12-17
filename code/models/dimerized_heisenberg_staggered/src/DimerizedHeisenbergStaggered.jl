"""
    DimerizedHeisenbergStaggered

Dimerized spin-1/2 antiferromagnetic Heisenberg chain in a staggered longitudinal magnetic field
on a periodic ring of L two-spin unit cells (d = 4, N = 2L spins, dimerization δ ≤ 1, staggered
field h ∈ ℝ):

    H_L = Σ_{j=1}^L [ (1 + δ) S_{2j-1}·S_{2j} + (1 - δ) S_{2j}·S_{2j+1}
                      - h (S_{2j-1}^z - S_{2j}^z) ].

Conjugating the second spin of every two-spin cell by J = 2i S^y = [0 1; -1 0] via
FRAME = I₂ ⊗ J preserves the ring spectrum identically and maps H_L to a real symmetric ring model
with exact rational reflected reflection positivity (F = SWAP₄):

    -h_bond = (1 - δ) Σ_{P ∈ {S^x, iS^y, S^z}} (I₂ ⊗ P) ⊗ (SWAP₄ (I₂ ⊗ P) SWAP₄),
    o_rot   = -(1 + δ) (S^x ⊗ S^x + (iS^y) ⊗ (iS^y) + S^z ⊗ S^z) - h (S^z ⊗ I₂ + I₂ ⊗ S^z).

Both frames preserve U(1) magnetization (charge [1, 0, 0, -1] physically, [0, 1, -1, 0] rotated).
"""
module DimerizedHeisenbergStaggered

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.RingModels: RingModel, rp_certificate, swap_matrix, is_frame_change
using CertifiedGaps.Spins: exact_spin_half

export Q, X, IY, Z, ONE, SWAP, FRAME, HEIS, STAG_Z, ROT_Z,
    SOURCES, POINTS, physical_model, rotated_model, rotated_rp, frame_identity, point_path

const Q = RationalBig

const X, IY, Z = let S = exact_spin_half(Q); (S.x, S.iy, S.z) end
const ONE = Matrix{Q}(I, 2, 2)

"Swap of the two spins inside a cell: the internal reflection F of the RP certificate."
const SWAP = swap_matrix(2)

"Exact orthogonal intra-cell frame rotation W = I₂ ⊗ (2i S^y) on the second spin of each cell."
const FRAME = kron(ONE, 2 * IY)

"Physical intra-cell Heisenberg interaction S₁ · S₂."
const HEIS = kron(X, X) - kron(IY, IY) + kron(Z, Z)

"Physical staggered cell field operator S₁^z - S₂^z."
const STAG_Z = kron(Z, ONE) - kron(ONE, Z)

"Rotated cell field operator S₁^z + S₂^z = FRAME' * STAG_Z * FRAME (symmetric under SWAP)."
const ROT_Z = kron(Z, ONE) + kron(ONE, Z)

_rotated_heis(J) = J * (-kron(X, X) - kron(IY, IY) - kron(Z, Z))

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (
    dirs = (),
    files = ("src/DimerizedHeisenbergStaggered.jl", "certify.jl", "check.jl"),
)

"""
    physical_model(δ, h) -> RingModel

Physical-frame ring of L two-spin cells: on-site term (1 + δ) S₁·S₂ - h (S₁^z - S₂^z) and
inter-cell bond (1 - δ) S₂·S₁', with conserved U(1) charge S₁^z + S₂^z = [1, 0, 0, -1].
"""
function physical_model(δ, h)
    δq, hq = Q(δ), Q(h)
    bond = (1 - δq) * kron(ONE, HEIS, ONE)
    onsite = (1 + δq) * HEIS - hq * STAG_Z
    RingModel(4, bond, onsite; charge = [1, 0, 0, -1],
        name = "Dimerized spin-1/2 Heisenberg + staggered field (delta = $δ, h = $h, physical)")
end

"""
    rotated_model(δ, h) -> RingModel

Rotated-frame ring of L two-spin cells (U = FRAME^{⊗L}): real symmetric model with exact
reflected reflection positivity (F = SWAP) and conserved U(1) charge S₁^z - S₂^z = [0, 1, -1, 0].
"""
function rotated_model(δ, h)
    δq, hq = Q(δ), Q(h)
    bond = kron(ONE, _rotated_heis(1 - δq), ONE)
    onsite = _rotated_heis(1 + δq) - hq * ROT_Z
    RingModel(4, bond, onsite; charge = [0, 1, -1, 0],
        name = "Dimerized spin-1/2 Heisenberg + staggered field (delta = $δ, h = $h, rotated)")
end

"""
    rotated_rp(model, δ) -> RPCertificate

Exact rational reflected reflection-positivity certificate of `rotated_model(δ, h)` for any
rational δ < 1, with factors I₂ ⊗ P (P ∈ {S^x, iS^y, S^z}), weight 1 - δ, and reflection SWAP.
"""
function rotated_rp(model::RingModel, δ)
    δq = Q(δ)
    δq < 1 || throw(ArgumentError("δ < 1 required for positive bond weight 1 - δ"))
    rp_certificate(model; factors = [kron(ONE, P) for P in (X, IY, Z)],
        weights = fill(1 - δq, 3), reflection = SWAP)
end
rotated_rp(δ, h) = rotated_rp(rotated_model(δ, h), δ)

"""
    frame_identity(δ, h) -> Bool

Exact rational check that `FRAME = I₂ ⊗ (2i S^y)` is orthogonal and conjugates
`physical_model(δ, h)` into `rotated_model(δ, h)` on both the cell term and the inter-cell bond.
"""
frame_identity(δ, h) = is_frame_change(physical_model(δ, h), rotated_model(δ, h), FRAME)

_rat_tag(q) = "$(numerator(q))_$(denominator(q))"
_tag(δ, h) = "d$(_rat_tag(δ))_h$(_rat_tag(h))"

"Certificate path results/certificate_d<n>_<d>_h<n>_<d>.json."
point_path(root, δ, h) = joinpath(root, "results", "certificate_$(_tag(δ, h)).json")

end
