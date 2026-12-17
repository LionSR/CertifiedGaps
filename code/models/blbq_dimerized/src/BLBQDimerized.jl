"""
    BLBQDimerized

Dimerized spin-1 bilinear-biquadratic (BLBQ) chain on a periodic ring of L two-spin unit cells
(d = 9, N = 2L spins) with biquadratic ratio λ ≥ 0 and dimerization 0 < δ < 1:

    H_L = Σ_{j=1}^L [ (1 + δ) h_BLBQ(2j-1, 2j; λ) + (1 - δ) h_BLBQ(2j, 2j+1; λ) ],

where h_BLBQ(a, b; λ) = S_a · S_b - λ (S_a · S_b)² (corresponding to λ = -tan θ ≥ 0 in the
cos θ (S·S) + sin θ (S·S)² convention: Haldane 0 ≤ λ < 1, Takhtajan-Babujian critical point
λ = 1, spontaneously dimerized λ > 1).

In the real Cartesian spin-1 basis {|x⟩, |y⟩, |z⟩} with G_α = i S^α, the single-bond interaction
satisfies the exact 10-factor real rational identity with zero shift for every λ ≥ 0:

    -h_BLBQ(λ) = (1 + λ/2) Σ_α G_α ⊗ G_α + λ Σ_a E_aa ⊗ E_aa
                 + (λ/2) Σ_{a<b} (E_ab + E_ba) ⊗ (E_ab + E_ba) + λ I₃ ⊗ I₃.

With internal cell reflection F = SWAP₉, lifting each factor A to I₃ ⊗ A gives exact 10-factor
reflected RP for all λ ≥ 0 and 0 ≤ δ < 1 with zero frame change. Cartan ℤ₂ parities P_z (`charge`
mod 2) and P_x (`symmetries = [PX_CELL]`), cell translations, and lattice reflection `SWAP9` split
the L = 4 cell ring (N = 8 spins, 6,561 states) into 24 real symmetric blocks (max dim ≤ 450).
"""
module BLBQDimerized

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.RingModels: RingModel, rp_certificate, swap_matrix

export Q, ID3, ID9, SWAP9, GX, GY, GZ, PZ_CHARGE, PX_CELL, SOURCES, POINTS,
    single_bond, dimer_model, dimer_rp, point_path

const Q = RationalBig

const ID3 = Matrix{Q}(I, 3, 3)
const ID9 = Matrix{Q}(I, 9, 9)
const SWAP9 = swap_matrix(3)

"Real antisymmetric spin-1 Cartesian generators G_α = i S^α."
const GX = Q[0 0 0; 0 0 -1; 0 1 0]
const GY = Q[0 0 1; 0 0 0; -1 0 0]
const GZ = Q[0 -1 0; 1 0 0; 0 0 0]

function _e(a::Int, b::Int)
    M = zeros(Q, 3, 3)
    M[a, b] = 1
    return M
end

const _E11 = _e(1, 1)
const _E22 = _e(2, 2)
const _E33 = _e(3, 3)
const _S12 = _e(1, 2) + _e(2, 1)
const _S13 = _e(1, 3) + _e(3, 1)
const _S23 = _e(2, 3) + _e(3, 2)

"Single-spin Cartesian ℤ₂ parities P_x = diag(1,-1,-1) and P_z = diag(-1,-1,1)."
const _PX3 = Diagonal(Q[1, -1, -1]) |> Matrix
const PX_CELL = kron(_PX3, _PX3)

"Cell mod-2 P_z parity charge (count of |z⟩ spins mod 2 in the two-spin cell)."
const PZ_CHARGE = [((a == 3) + (b == 3)) % 2 for a in 1:3 for b in 1:3]

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/BLBQDimerized.jl", "certify.jl", "check.jl"))

"""
    single_bond(λ) -> Matrix{RationalBig}

Exact 9×9 Cartesian spin-1 BLBQ bond S₁·S₂ - λ (S₁·S₂)².
"""
function single_bond(λ)
    λq = Q(λ)
    ss = -(kron(GX, GX) + kron(GY, GY) + kron(GZ, GZ))
    return ss - λq * (ss * ss)
end

"""
    dimer_model(λ, δ) -> RingModel

Cartesian-basis exact rational `RingModel` of the dimerized spin-1 BLBQ chain on two-spin cells
(strong intra-cell bond 1 + δ, weak inter-cell bond 1 - δ).
"""
function dimer_model(λ, δ)
    λq, δq = Q(λ), Q(δ)
    sb = single_bond(λq)
    o = (1 + δq) * sb
    # Inter-cell bond acts on spin 2 of cell j and spin 1 of cell j+1:
    # sum_{p} (I₃ ⊗ A_p) ⊗ (B_p ⊗ I₃) where sb = sum_p A_p ⊗ B_p.
    # Direct exact construction in the 81×81 two-cell basis ((a,b),(c,d)) -> ((a',b'),(c',d')):
    h = zeros(Q, 81, 81)
    for a in 0:2, b in 0:2, c in 0:2, d in 0:2
        row = (3a + b) * 9 + (3c + d) + 1
        for bp in 0:2, cp in 0:2
            val = sb[3b + c + 1, 3bp + cp + 1]
            if !iszero(val)
                col = (3a + bp) * 9 + (3cp + d) + 1
                h[row, col] = (1 - δq) * val
            end
        end
    end
    RingModel(9, h, o; charge = PZ_CHARGE, modulus = 2,
        symmetries = [PX_CELL], reflection = SWAP9,
        name = "Dimerized spin-1 BLBQ chain (λ = $λ, δ = $δ)")
end

"""
    dimer_rp(model, λ, δ) -> RPCertificate

Exact 10-factor rational reflected RP certificate (F = SWAP9, zero shift) for λ ≥ 0 and 0 ≤ δ < 1.
"""
function dimer_rp(model::RingModel, λ, δ)
    λq, δq = Q(λ), Q(δ)
    λq >= 0 || throw(ArgumentError("λ ≥ 0 required for reflection positivity"))
    0 <= δq < 1 || throw(ArgumentError("0 ≤ δ < 1 required"))
    w = 1 - δq
    factors = Matrix{Q}[
        kron(ID3, GX), kron(ID3, GY), kron(ID3, GZ),
    ]
    weights = Q[
        w * (1 + λq // 2), w * (1 + λq // 2), w * (1 + λq // 2),
    ]
    if λq > 0
        append!(factors, Matrix{Q}[
            kron(ID3, _E11), kron(ID3, _E22), kron(ID3, _E33),
            kron(ID3, _S12), kron(ID3, _S13), kron(ID3, _S23),
            ID9,
        ])
        append!(weights, Q[
            w * λq, w * λq, w * λq,
            w * (λq // 2), w * (λq // 2), w * (λq // 2),
            w * λq,
        ])
    end
    rp_certificate(model; factors, weights, reflection = SWAP9)
end
dimer_rp(λ, δ) = dimer_rp(dimer_model(λ, δ), λ, δ)

function _rat_tag(q)
    s = numerator(q) < 0 ? "m$(-numerator(q))" : "$(numerator(q))"
    return "$(s)_$(denominator(q))"
end
_tag(λ, δ) = "lam$(_rat_tag(λ))_d$(_rat_tag(δ))"

"Certificate path results/certificate_lam<λ>_d<δ>.json."
point_path(root, λ, δ) = joinpath(root, "results", "certificate_$(_tag(λ, δ)).json")

end
