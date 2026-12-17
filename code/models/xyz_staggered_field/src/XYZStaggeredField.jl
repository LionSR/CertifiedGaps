"""
    XYZStaggeredField

Periodic antiferromagnetic spin-1/2 XYZ chain in a staggered longitudinal field on an even ring
of `L` sites (`d = 2`):

    H_L = ∑_{j=1}^L (Jx Sˣⱼ Sˣⱼ₊₁ + Jy Sʸⱼ Sʸⱼ₊₁ + Jz Sᶻⱼ Sᶻⱼ₊₁) - h ∑_{j=1}^L (-1)ʲ Sᶻⱼ,

with `Jx, Jy, Jz ≥ 0` and `h ∈ ℝ`.

Conjugating every odd site of an even ring by the exact real orthogonal π-rotation
`U = 2 i Sʸ = [0 1; -1 0]` sends `(Sˣ, i Sʸ, Sᶻ) ↦ (-Sˣ, +i Sʸ, -Sᶻ)` and yields the
translation-invariant 1-site reflection-positive ring (`F = I₂`, zero shift):

    -h_rot = Jx (Sˣ ⊗ Sˣ) + Jy (iSʸ ⊗ iSʸ) + Jz (Sᶻ ⊗ Sᶻ),      o_rot = -h Sᶻ.

Mod-2 `Sᶻ` parity (`charge = [0, 1]`, `modulus = 2`), lattice translations, and plain site
reflection (`reflection = I₂`) split the 12-site ring (4,096 states) into 28 real symmetric
blocks of maximum dimension at most 120.
"""
module XYZStaggeredField

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.Spins: exact_spin_half
using CertifiedGaps.RingModels: RingModel, rp_certificate

export Q, X, J, Z, I2, U, SOURCES, POINTS,
    physical_bond, rotated_bond, physical_ring_matrix, site_model, site_rp, point_path

const Q = RationalBig

"Spin-1/2 exact rational matrices X = Sˣ, J = iSʸ (real antisymmetric), Z = Sᶻ, and I₂."
const X, J, Z, I2 = let S = exact_spin_half(Q); (S.x, S.iy, S.z, S.id) end

"Exact real orthogonal π-rotation about y, U = 2 i Sʸ = e^{iπSʸ}, applied to odd sites."
const U = 2 * J

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/XYZStaggeredField.jl", "certify.jl", "check.jl"))

"Physical bond Jx Sˣ⊗Sˣ + Jy Sʸ⊗Sʸ + Jz Sᶻ⊗Sᶻ = Jx X⊗X - Jy J⊗J + Jz Z⊗Z."
function physical_bond(Jx, Jy, Jz)
    return Q(Jx) * kron(X, X) - Q(Jy) * kron(J, J) + Q(Jz) * kron(Z, Z)
end

"Rotated bond -(Jx X⊗X + Jy J⊗J + Jz Z⊗Z): `physical_bond` conjugated by U on one endpoint."
function rotated_bond(Jx, Jy, Jz)
    return -(Q(Jx) * kron(X, X) + Q(Jy) * kron(J, J) + Q(Jz) * kron(Z, Z))
end

"""
    physical_ring_matrix(Jx, Jy, Jz, h, L) -> Matrix{RationalBig}

Explicit `2^L × 2^L` physical-frame ring Hamiltonian for small-ring unit tests (`L` even).
"""
function physical_ring_matrix(Jx, Jy, Jz, h, L::Int)
    dim = 1 << L
    H = zeros(Q, dim, dim)
    pb = physical_bond(Jx, Jy, Jz)
    hq = Q(h)
    # Bond terms (j, j+1 mod L), 1-indexed spins with bit (L - j) as spin j
    for j in 1:L
        jnext = j == L ? 1 : j + 1
        s1 = L - j
        s2 = L - jnext
        for col in 0:(dim - 1)
            a = ((col >> s1) & 1) + 1
            b = ((col >> s2) & 1) + 1
            col2 = 2 * (a - 1) + b
            for a2 in 1:2, b2 in 1:2
                val = pb[2 * (a2 - 1) + b2, col2]
                iszero(val) && continue
                row = (col & ~(1 << s1) & ~(1 << s2)) | ((a2 - 1) << s1) | ((b2 - 1) << s2)
                H[row + 1, col + 1] += val
            end
        end
    end
    # Staggered on-site term -h (-1)^j Sᶻ_j (site j=1 has +h Sᶻ, site j=2 has -h Sᶻ)
    for j in 1:L
        coeff = isodd(j) ? hq : -hq
        s1 = L - j
        for col in 0:(dim - 1)
            a = ((col >> s1) & 1) + 1
            H[col + 1, col + 1] += coeff * Z[a, a]
        end
    end
    return H
end

"""
    site_model(Jx, Jy, Jz, h) -> RingModel

Rotated-frame 1-site `RingModel` (`d = 2`) with mod-2 `Sᶻ` parity and site reflection `I₂`.
"""
function site_model(Jx, Jy, Jz, h)
    return RingModel(2, rotated_bond(Jx, Jy, Jz), -Q(h) * Z;
        charge = [0, 1], modulus = 2, reflection = I2,
        name = "spin-1/2 XYZ staggered ($Jx, $Jy, $Jz, $h), rotated frame")
end

"""
    site_rp(model, Jx, Jy, Jz) -> RPCertificate

Exact real rational reflection-positivity certificate `-h_rot = ∑ w_α C_α ⊗ C_α` with
`C_α ∈ {X, J, Z}` and positive weights among `(Jx, Jy, Jz)` (`F = I₂`, zero shift).
"""
function site_rp(model::RingModel, Jx, Jy, Jz)
    ws = Q[]
    fs = Matrix{Q}[]
    for (w, F) in ((Q(Jx), X), (Q(Jy), J), (Q(Jz), Z))
        w < 0 && throw(ArgumentError("coupling weight $w must be nonnegative"))
        if w > 0
            push!(ws, w)
            push!(fs, F)
        end
    end
    return rp_certificate(model; factors = fs, weights = ws)
end

_tag(x) = replace(string(Rational{Int}(x)), "//" => "_")

"Canonical certificate path for `(Jx, Jy, Jz, h)` under `root/results/`."
function point_path(root::AbstractString, Jx, Jy, Jz, h)
    name = "certificate_Jx$(_tag(Jx))_Jy$(_tag(Jy))_Jz$(_tag(Jz))_h$(_tag(h)).json"
    return joinpath(root, "results", name)
end

end
