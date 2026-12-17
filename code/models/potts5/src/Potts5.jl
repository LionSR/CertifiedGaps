"""
    Potts5

Five-state quantum Potts chain on a periodic ring of L sites (local dimension d = 5,
transverse field g > 0; first q-state Potts chain with a first-order quantum phase transition at
the Kramers-Wannier self-dual point g_c = 1):

    H_L = -Σ_{j=1}^L Σ_{m=1}^4 Z_j^m (Z_{j+1}†)^m - g Σ_{j=1}^L Σ_{m=1}^4 X_j^m
        = -Σ_{j=1}^L (5 Σ_{a=0}^4 P_{a,j} P_{a,j+1} - I) - g Σ_{j=1}^L (J₅ - I₅)_j.

Two exact rational frames are defined and linked by an exact cyclotomic ℚ(ω₅) 5-point DFT
equivalence (`dft_frame_identity`, zero floating-point arithmetic):

1. `physical_model(g)`: physical computational basis, with exact rational reflection positivity
   `-h_phys = 5 Σ_{a=0}^4 Q_a ⊗ Q_a`, `Q_a = P_a - (1/5) I₅`, `F = I₅` (`physical_rp`).
2. `dual_model(g)`: ℤ₅ Fourier basis, with diagonal `o_dual = -g diag(4, -1, -1, -1, -1)`, exact
   integer reflected RP `-h_dual = Σ_{m=1}^4 X^m ⊗ (R X^m R)` (`R|k⟩ = |-k mod 5⟩`, `dual_rp`),
   and exact symmetries `charge = [0, 1, 2, 3, 4]` (`modulus = 5`), `flip = R`, `reflection = I₅`.
"""
module Potts5

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig, round_up
using CertifiedGaps.RingModels: RingModel, rp_certificate
using CertifiedGaps.RitzBounds: partial_ring_spectrum

export Q, ID5, J5, X_SHIFT, R_FLIP, Cyc5, SOURCES, POINTS, RITZ_N0, RITZ_LEVELS, PAD,
    physical_model, physical_rp, dual_model, dual_rp, dft_frame_identity,
    doubled_ring_bounds, padded_seed, point_path, partial_spectrum_path

const Q = RationalBig

const ID5 = Matrix{Q}(I, 5, 5)
const J5 = fill(Q(1), 5, 5)

"Cyclic shift matrix X|a⟩ = |a + 1 mod 5⟩."
const X_SHIFT = let M = zeros(Q, 5, 5)
    for a in 0:4
        M[mod(a + 1, 5) + 1, a + 1] = 1
    end
    M
end

"Charge-conjugation involution R|k⟩ = |-k mod 5⟩."
const R_FLIP = let M = zeros(Q, 5, 5)
    for k in 0:4
        M[mod(-k, 5) + 1, k + 1] = 1
    end
    M
end

# Exact arithmetic in ℚ(ω₅), represented as c₀ + c₁ω + c₂ω² + c₃ω³ with ω⁴ = -1 - ω - ω² - ω³.
struct Cyc5
    c::NTuple{4,Q}
end
Cyc5(x::Union{Integer,Rational}) = Cyc5((Q(x), Q(0), Q(0), Q(0)))

const _OMEGA_POW = (
    Cyc5((Q(1), Q(0), Q(0), Q(0))),
    Cyc5((Q(0), Q(1), Q(0), Q(0))),
    Cyc5((Q(0), Q(0), Q(1), Q(0))),
    Cyc5((Q(0), Q(0), Q(0), Q(1))),
    Cyc5((Q(-1), Q(-1), Q(-1), Q(-1))),
)
omega_pow(k::Integer) = _OMEGA_POW[mod(k, 5) + 1]

Base.:(==)(a::Cyc5, b::Cyc5) = a.c == b.c
Base.:+(a::Cyc5, b::Cyc5) = Cyc5(ntuple(i -> a.c[i] + b.c[i], 4))
Base.:-(a::Cyc5, b::Cyc5) = Cyc5(ntuple(i -> a.c[i] - b.c[i], 4))
Base.:*(q::Q, a::Cyc5) = Cyc5(ntuple(i -> q * a.c[i], 4))
function Base.:*(a::Cyc5, b::Cyc5)
    acc = Cyc5(0)
    for i in 0:3, j in 0:3
        p = a.c[i + 1] * b.c[j + 1]
        iszero(p) || (acc = acc + p * omega_pow(i + j))
    end
    return acc
end
Base.conj(a::Cyc5) = Cyc5((a.c[1] - a.c[2], -a.c[2], a.c[4] - a.c[2], a.c[3] - a.c[2]))
Base.zero(::Type{Cyc5}) = Cyc5(0)
Base.one(::Type{Cyc5}) = Cyc5(1)

const _F5 = [omega_pow(k * a) for k in 0:4, a in 0:4]
const _F5_ADJ = [conj(_F5[a, k]) for k in 1:5, a in 1:5]

function _cyc_mul(A::Matrix{Cyc5}, B::Matrix{Cyc5})
    m, k = size(A)
    k2, n = size(B)
    k == k2 || throw(DimensionMismatch())
    C = fill(Cyc5(0), m, n)
    for j in 1:n, r in 1:k
        b = B[r, j]
        b == Cyc5(0) && continue
        for i in 1:m
            a = A[i, r]
            a == Cyc5(0) && continue
            C[i, j] = C[i, j] + a * b
        end
    end
    return C
end

function _cyc_kron(A::Matrix{Cyc5}, B::Matrix{Cyc5})
    ma, na = size(A)
    mb, nb = size(B)
    C = fill(Cyc5(0), ma * mb, na * nb)
    for ja in 1:na, jb in 1:nb, ia in 1:ma, ib in 1:mb
        C[(ia - 1) * mb + ib, (ja - 1) * nb + jb] = A[ia, ja] * B[ib, jb]
    end
    return C
end

const _H_PHYS = let H = copy(Matrix{Q}(I, 25, 25))
    for a in 0:4
        idx = a * 5 + a + 1
        H[idx, idx] -= 5
    end
    H
end

const _H_DUAL = let H = zeros(Q, 25, 25)
    for m in 1:4
        Xm = X_SHIFT^m
        H .-= kron(Xm, transpose(Xm))
    end
    H
end

const _O_DUAL_DIAG = Q[-4, 1, 1, 1, 1]

"Seed length (sites) of the coupled Ritz seeds; the doubled ring has 2n₀ = 8 sites."
const RITZ_N0 = 4

"Number of lowest levels bounded per real symmetry block at L = 8."
const RITZ_LEVELS = 12

"Grid for padding coupled seed defects so replays stay strictly below stored bounds."
const PAD = big(10)^8

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/Potts5.jl", "certify.jl", "check.jl"))

"""
    physical_model(g) -> RingModel

Five-state quantum Potts chain in the physical computational basis at transverse field `g`.
"""
function physical_model(g)
    gq = Q(g)
    onsite = -gq * (J5 - ID5)
    RingModel(5, _H_PHYS, onsite; reflection = ID5,
        name = "5-state quantum Potts chain (g = $g, physical)")
end

"""
    physical_rp(model) -> RPCertificate

Exact rational reflection-positivity certificate `-h_phys = 5 Σ_{a=0}^4 Q_a ⊗ Q_a` (`F = I₅`),
with real diagonal factors `Q_a = P_a - (1/5) I₅`.
"""
function physical_rp(model::RingModel)
    factors = [let M = -fill(Q(0), 5, 5) + (-Q(1, 5)) * ID5; M[a, a] += 1; M end for a in 1:5]
    rp_certificate(model; factors, weights = fill(Q(5), 5))
end
physical_rp(g) = physical_rp(physical_model(g))

"""
    dual_model(g) -> RingModel

Five-state quantum Potts chain in the ℤ₅ Fourier (dual) basis at transverse field `g`, with
exact ℤ₅ charge `[0, 1, 2, 3, 4]` (`modulus = 5`), charge conjugation `flip = R_FLIP`, and
trivial lattice reflection `ID5`.
"""
function dual_model(g)
    gq = Q(g)
    onsite = Diagonal(gq .* _O_DUAL_DIAG) |> Matrix
    RingModel(5, _H_DUAL, onsite; charge = [0, 1, 2, 3, 4], modulus = 5,
        flip = R_FLIP, reflection = ID5,
        name = "5-state quantum Potts chain (g = $g, Z5 Fourier dual)")
end

"""
    dual_rp(model) -> RPCertificate

Exact integer reflected reflection-positivity certificate of `dual_model(g)`:
`-h_dual = Σ_{m=1}^4 X^m ⊗ (R X^m R)` with internal reflection `R_FLIP`.
"""
dual_rp(model::RingModel) = rp_certificate(model;
    factors = [X_SHIFT^m for m in 1:4], weights = fill(Q(1), 4), reflection = R_FLIP)
dual_rp(g) = dual_rp(dual_model(g))

"""
    dft_frame_identity(g) -> Bool

Exact cyclotomic ℚ(ω₅) verification that the 5-point unitary DFT `F = F5 / √5` satisfies
`F F† = I₅`, `F o_phys F† = o_dual`, and `(F ⊗ F) h_phys (F† ⊗ F†) = h_dual` (zero floats).
"""
function dft_frame_identity(g)
    gq = Q(g)
    id5_c = [i == j ? Cyc5(5) : Cyc5(0) for i in 1:5, j in 1:5]
    _cyc_mul(_F5, _F5_ADJ) == id5_c || return false
    o_p = Cyc5.(-gq * (J5 - ID5))
    o_d = Cyc5.(5 * Matrix(Diagonal(gq .* _O_DUAL_DIAG)))
    _cyc_mul(_cyc_mul(_F5, o_p), _F5_ADJ) == o_d || return false
    F2 = _cyc_kron(_F5, _F5)
    F2_adj = _cyc_kron(_F5_ADJ, _F5_ADJ)
    _cyc_mul(_cyc_mul(F2, Cyc5.(_H_PHYS)), F2_adj) == Cyc5.(25 * _H_DUAL)
end

"""
    doubled_ring_bounds(g; howmany = RITZ_LEVELS, progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh-Ritz upper bounds on the lowest `howmany` levels of every real symmetry block
of the 8-site ring in the ℤ₅ Fourier basis.
"""
doubled_ring_bounds(g; howmany = RITZ_LEVELS, progress = false) =
    partial_ring_spectrum(dual_model(g), 2 * RITZ_N0;
        howmany = _ -> howmany, dense_max = 500, progress)

"""
    padded_seed(seed) -> NamedTuple

Raise `eps_s` and `eps_t` by `1/PAD` and round up to `1/PAD` so cross-platform replays stay
strictly below the stored seed defects.
"""
padded_seed(seed) = merge(seed, (;
    eps_s = round_up(seed.eps_s + 1 // PAD, PAD),
    eps_t = round_up(seed.eps_t + 1 // PAD, PAD),
))

_rat_tag(q) = "$(numerator(q))_$(denominator(q))"
point_path(root, g) = joinpath(root, "results", "certificate_g$(_rat_tag(g)).json")
partial_spectrum_path(root, g) = joinpath(root, "results", "partial_spectrum_g$(_rat_tag(g)).json")

end
