"""
    FrustratedTwoLegTFIM

Frustrated two-leg transverse-field Ising ladder with diagonal (cross-plaquette) Ising couplings
J_× ∈ [-1, 1] on a periodic ring of L two-spin rungs (d = 4, N = 2L spins):

    H_L = -Σ_{j=1}^L [ Z_{1,j} Z_{1,j+1} + Z_{2,j} Z_{2,j+1}
                       + J_× (Z_{1,j} Z_{2,j+1} + Z_{2,j} Z_{1,j+1})
                       + Z_{1,j} Z_{2,j} ]
          - g Σ_{j=1}^L (X_{1,j} + X_{2,j}).

In the physical Z-basis (zero shift, F = I₄), the bond satisfies the exact rank-2 rational
reflection-positivity identity for all |J_×| ≤ 1:

    -h_phys = ((1 + J_×)/2) (Z₁ + Z₂) ⊗ (Z₁ + Z₂) + ((1 - J_×)/2) (Z₁ - Z₂) ⊗ (Z₁ - Z₂).

Conjugating every rung by the exact rational orthogonal Hadamard frame W = (H ⊗ H)/2 swaps
X ↔ Z, preserving the exact rank-2 RP form (factors X₁ ± X₂) while making the global ℤ₂
spin-flip parity diagonal (`charge = [0, 1, 1, 0]`, `modulus = 2`) alongside leg exchange
`SWAP` and trivial lattice reflection `ID4` (20 real symmetric blocks at L = 8, max dim ≤ 2,116).
"""
module FrustratedTwoLegTFIM

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.RingModels: RingModel, rp_certificate, swap_matrix, is_frame_change

export Q, PX, PZ, ID2, ID4, SWAP4, HAD4, SOURCES, POINTS,
    physical_model, physical_rp, hadamard_model, hadamard_rp, frame_identity, point_path

const Q = RationalBig

const PX = Q[0 1; 1 0]
const PZ = Q[1 0; 0 -1]
const ID2 = Matrix{Q}(I, 2, 2)
const ID4 = Matrix{Q}(I, 4, 4)

"Leg-exchange involution swapping the two spins of a rung."
const SWAP4 = swap_matrix(2)

"Exact rational orthogonal Hadamard frame W = (H ⊗ H)/2 on a two-spin rung (Wᵀ = W, W² = I₄)."
const HAD4 = let H = Q[1 1; 1 -1]; (1 // 2) * kron(H, H) end

const _Z1 = kron(PZ, ID2)
const _Z2 = kron(ID2, PZ)
const _X1 = kron(PX, ID2)
const _X2 = kron(ID2, PX)
const _ZZ = kron(PZ, PZ)
const _XX = kron(PX, PX)

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/FrustratedTwoLegTFIM.jl", "certify.jl", "check.jl"))

"""
    physical_model(Jx, g) -> RingModel

Physical Z-basis exact rational `RingModel` of the frustrated two-leg TFIM ladder at diagonal
coupling `Jx` and transverse field `g`.
"""
function physical_model(Jx, g)
    Jxq, gq = Q(Jx), Q(g)
    h = -(kron(_Z1, _Z1) + kron(_Z2, _Z2) + Jxq * (kron(_Z1, _Z2) + kron(_Z2, _Z1)))
    o = -_ZZ - gq * (_X1 + _X2)
    RingModel(4, h, o; symmetries = [kron(PX, PX), SWAP4], reflection = ID4,
        name = "Frustrated two-leg TFIM ladder (Jx = $Jx, g = $g, physical)")
end

"""
    physical_rp(model, Jx) -> RPCertificate

Exact rank-2 rational reflection-positivity certificate in the physical Z-basis for |Jx| ≤ 1.
"""
function physical_rp(model::RingModel, Jx)
    Jxq = Q(Jx)
    abs(Jxq) <= 1 || throw(ArgumentError("|Jx| ≤ 1 required for reflection positivity"))
    factors = Matrix{Q}[]
    weights = Q[]
    wp = (1 + Jxq) // 2
    wm = (1 - Jxq) // 2
    if wp > 0
        push!(factors, _Z1 + _Z2)
        push!(weights, wp)
    end
    if wm > 0
        push!(factors, _Z1 - _Z2)
        push!(weights, wm)
    end
    rp_certificate(model; factors, weights)
end
physical_rp(Jx, g) = physical_rp(physical_model(Jx, g), Jx)

"""
    hadamard_model(Jx, g) -> RingModel

Hadamard-frame exact rational `RingModel` (`U = HAD4^{⊗L}`) with diagonal ℤ₂ parity charge
`[0, 1, 1, 0]` (`modulus = 2`), leg exchange `SWAP4`, and trivial lattice reflection `ID4`.
"""
function hadamard_model(Jx, g)
    Jxq, gq = Q(Jx), Q(g)
    h = -(kron(_X1, _X1) + kron(_X2, _X2) + Jxq * (kron(_X1, _X2) + kron(_X2, _X1)))
    o = -_XX - gq * (_Z1 + _Z2)
    RingModel(4, h, o; charge = [0, 1, 1, 0], modulus = 2,
        symmetries = [SWAP4], reflection = ID4,
        name = "Frustrated two-leg TFIM ladder (Jx = $Jx, g = $g, Hadamard)")
end

"""
    hadamard_rp(model, Jx) -> RPCertificate

Exact rank-2 rational reflection-positivity certificate in the Hadamard frame for |Jx| ≤ 1.
"""
function hadamard_rp(model::RingModel, Jx)
    Jxq = Q(Jx)
    abs(Jxq) <= 1 || throw(ArgumentError("|Jx| ≤ 1 required for reflection positivity"))
    factors = Matrix{Q}[]
    weights = Q[]
    wp = (1 + Jxq) // 2
    wm = (1 - Jxq) // 2
    if wp > 0
        push!(factors, _X1 + _X2)
        push!(weights, wp)
    end
    if wm > 0
        push!(factors, _X1 - _X2)
        push!(weights, wm)
    end
    rp_certificate(model; factors, weights)
end
hadamard_rp(Jx, g) = hadamard_rp(hadamard_model(Jx, g), Jx)

"""
    frame_identity(Jx, g) -> Bool

Exact rational check that `HAD4` is orthogonal and conjugates `physical_model(Jx, g)` into
`hadamard_model(Jx, g)` on both the rung term and the inter-rung bond.
"""
frame_identity(Jx, g) = is_frame_change(physical_model(Jx, g), hadamard_model(Jx, g), HAD4)

function _rat_tag(q)
    s = numerator(q) < 0 ? "m$(-numerator(q))" : "$(numerator(q))"
    return "$(s)_$(denominator(q))"
end
_tag(Jx, g) = "Jx$(_rat_tag(Jx))_g$(_rat_tag(g))"

"Certificate path results/certificate_Jx<tag>_g<tag>.json."
point_path(root, Jx, g) = joinpath(root, "results", "certificate_$(_tag(Jx, g)).json")

end
