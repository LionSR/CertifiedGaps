"""
    FrustratedXXZLadder

Frustrated two-leg spin-1/2 XXZ ladder with cross-plaquette diagonal exchange J_× ∈ [-1, 1],
XXZ anisotropy Δ ≥ 0, and rung coupling J_⊥ > 0 on a periodic ring of L two-spin rungs (d = 4,
N = 2L spins):

    H_L = Σ_{j=1}^L [ h_XXZ((1,j),(1,j+1); Δ) + h_XXZ((2,j),(2,j+1); Δ)
                      + J_× (h_XXZ((1,j),(2,j+1); Δ) + h_XXZ((2,j),(1,j+1); Δ))
                      + J_⊥ h_XXZ((1,j),(2,j); Δ) ],

where h_XXZ(a,b; Δ) = S_a^x S_b^x + S_a^y S_b^y + Δ S_a^z S_b^z = S_a^x S_b^x - G_a^y G_b^y
+ Δ S_a^z S_b^z with G^y = i S^y.

In the unrotated physical S^z basis (zero frame change, zero shift), the real symmetric cell
involution F = (2i S^y) ⊗ (2i S^y) satisfies F o F = o and the exact rational reflected RP
factorization for all Δ ≥ 0 and |J_×| ≤ 1:

    -h_bond = ((1 + J_×)/2) (C_{x,+} ⊗ F C_{x,+} F + C_{y,+} ⊗ F C_{y,+} F
                             + Δ C_{z,+} ⊗ F C_{z,+} F)
            + ((1 - J_×)/2) (C_{x,-} ⊗ F C_{x,-} F + C_{y,-} ⊗ F C_{y,-} F
                             + Δ C_{z,-} ⊗ F C_{z,-} F),

with C_{x,±} = S₁^x ± S₂^x, C_{y,±} = G₁^y ± G₂^y, C_{z,±} = S₁^z ± S₂^z. Total rung magnetization
`charge = [2, 0, 0, -2]`, global spin flip `X ⊗ X`, leg swap `SWAP4`, rung translations, and
trivial lattice reflection `ID4` split L = 8 rungs into 91 real symmetric blocks (max dim 715).
"""
module FrustratedXXZLadder

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.RingModels: RingModel, rp_certificate, swap_matrix

export Q, SX, GY, SZ, PX, ID2, ID4, SWAP4, FLIP4, F_REFL, SOURCES, POINTS,
    ladder_model, ladder_rp, point_path

const Q = RationalBig

const SX = Q[0 1 // 2; 1 // 2 0]
const GY = Q[0 1 // 2; -1 // 2 0]
const SZ = Q[1 // 2 0; 0 -1 // 2]
const PX = Q[0 1; 1 0]
const ID2 = Matrix{Q}(I, 2, 2)
const ID4 = Matrix{Q}(I, 4, 4)

"Leg-exchange involution swapping the two spins of a rung."
const SWAP4 = swap_matrix(2)

"Global spin-flip involution X ⊗ X reversing rung magnetization charge q ↦ -q."
const FLIP4 = kron(PX, PX)

"Real symmetric cell reflection F = (2i S^y) ⊗ (2i S^y) satisfying Fᵀ = F and F² = I₄."
const F_REFL = let U = 2 * GY; kron(U, U) end

const _SX1 = kron(SX, ID2)
const _SX2 = kron(ID2, SX)
const _GY1 = kron(GY, ID2)
const _GY2 = kron(ID2, GY)
const _SZ1 = kron(SZ, ID2)
const _SZ2 = kron(ID2, SZ)

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/FrustratedXXZLadder.jl", "certify.jl", "check.jl"))

"""
    ladder_model(Jx, Δ, Jperp) -> RingModel

Physical S^z-basis exact rational `RingModel` of the frustrated two-leg spin-1/2 XXZ ladder at
diagonal coupling `Jx`, anisotropy `Δ`, and rung coupling `Jperp`.
"""
function ladder_model(Jx, Δ, Jperp)
    Jxq, Δq, Jpq = Q(Jx), Q(Δ), Q(Jperp)
    h11 = kron(_SX1, _SX1) - kron(_GY1, _GY1) + Δq * kron(_SZ1, _SZ1)
    h22 = kron(_SX2, _SX2) - kron(_GY2, _GY2) + Δq * kron(_SZ2, _SZ2)
    h12 = kron(_SX1, _SX2) - kron(_GY1, _GY2) + Δq * kron(_SZ1, _SZ2)
    h21 = kron(_SX2, _SX1) - kron(_GY2, _GY1) + Δq * kron(_SZ2, _SZ1)
    h = h11 + h22 + Jxq * (h12 + h21)
    o = Jpq * (kron(SX, SX) - kron(GY, GY) + Δq * kron(SZ, SZ))
    RingModel(4, h, o; charge = [2, 0, 0, -2], flip = FLIP4,
        symmetries = [SWAP4], reflection = ID4,
        name = "Frustrated two-leg XXZ ladder (Jx = $Jx, Δ = $Δ, J⊥ = $Jperp)")
end

"""
    ladder_rp(model, Jx, Δ) -> RPCertificate

Exact rational reflected RP certificate (F = F_REFL) in the physical S^z basis for |Jx| ≤ 1, Δ ≥ 0.
"""
function ladder_rp(model::RingModel, Jx, Δ)
    Jxq, Δq = Q(Jx), Q(Δ)
    abs(Jxq) <= 1 || throw(ArgumentError("|Jx| ≤ 1 required for reflection positivity"))
    Δq >= 0 || throw(ArgumentError("Δ ≥ 0 required for reflection positivity"))
    factors = Matrix{Q}[]
    weights = Q[]
    wp = (1 + Jxq) // 2
    wm = (1 - Jxq) // 2
    if wp > 0
        push!(factors, _SX1 + _SX2); push!(weights, wp)
        push!(factors, _GY1 + _GY2); push!(weights, wp)
        if Δq > 0
            push!(factors, _SZ1 + _SZ2); push!(weights, Δq * wp)
        end
    end
    if wm > 0
        push!(factors, _SX1 - _SX2); push!(weights, wm)
        push!(factors, _GY1 - _GY2); push!(weights, wm)
        if Δq > 0
            push!(factors, _SZ1 - _SZ2); push!(weights, Δq * wm)
        end
    end
    rp_certificate(model; factors, weights, reflection = F_REFL)
end
ladder_rp(Jx, Δ, Jperp) = ladder_rp(ladder_model(Jx, Δ, Jperp), Jx, Δ)

function _rat_tag(q)
    s = numerator(q) < 0 ? "m$(-numerator(q))" : "$(numerator(q))"
    return "$(s)_$(denominator(q))"
end
_tag(Jx, Δ, Jperp) = "Jx$(_rat_tag(Jx))_D$(_rat_tag(Δ))_Jp$(_rat_tag(Jperp))"

"Certificate path results/certificate_Jx<Jx>_D<Δ>_Jp<Jperp>.json."
point_path(root, Jx, Δ, Jperp) = joinpath(root, "results", "certificate_$(_tag(Jx, Δ, Jperp)).json")

end
