"""
    SpinOneBLBQLargeD

Spin-1 bilinear-biquadratic (BLBQ) chain with uniaxial single-ion anisotropy D > 0 on a periodic
ring of L sites (local dimension d = 3, λ ≥ 0, D > 0):

    H_L = Σ_{j=1}^L [ S_j · S_{j+1} - λ (S_j · S_{j+1})^2 ] + D Σ_{j=1}^L (S_j^z)^2.

In the unrotated Cartesian spin-1 basis |x⟩, |y⟩, |z⟩ (zero frame change, zero constant shift,
trivial internal reflection F = I₃), the real antisymmetric generators G_α = i S^α satisfy
-S₁ · S₂ = Σ_α G_α ⊗ G_α = K - SWAP₉ (K = Σ_{a,b} |a,a⟩⟨b,b| = 3 P₀), so
(S₁ · S₂)^2 = I₉ + K, yielding the exact 10-factor rational reflection-positivity identity:

    -h = (1 + λ/2) Σ_α G_α ⊗ G_α + λ I₃ ⊗ I₃ + λ Σ_a E_aa ⊗ E_aa + (λ/2) Σ_{a<b} S_ab ⊗ S_ab

with diagonal real symmetric on-site term o = D (S^z)^2 = D diag(1, 1, 0). The Cartesian
Hamiltonian conserves ℤ₂ parity charge [1, 1, 0] (mod 2), the on-site involution SWAP_XY
(|x⟩ ↔ |y⟩), translations, and trivial lattice reflection I₃, producing 28 real symmetric blocks
at L = 12 (max dim ≤ 11,200).
"""
module SpinOneBLBQLargeD

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig, round_up
using CertifiedGaps.RingModels: RingModel, rp_certificate
using CertifiedGaps.RitzBounds: partial_ring_spectrum

export Q, ID3, GX, GY, GZ, SZ2, SWAP_XY, EXCHANGE, EXCHANGE_SQ,
    SOURCES, POINTS, RITZ_N0, RITZ_LEVELS, PAD,
    blbq_largeD_model, blbq_largeD_rp, doubled_ring_bounds, padded_seed,
    point_path, partial_spectrum_path, sz_basis_hamiltonian

const Q = RationalBig

const ID3 = Matrix{Q}(I, 3, 3)

"Real antisymmetric Cartesian spin-1 generators G_α = i S^α, (G_α)_{ab} = -ε_{αab}."
const GX = Q[0 0 0; 0 0 -1; 0 1 0]
const GY = Q[0 0 1; 0 0 0; -1 0 0]
const GZ = Q[0 -1 0; 1 0 0; 0 0 0]

"Single-ion anisotropy operator (S^z)^2 = -G_z^2 = diag(1, 1, 0) in the Cartesian basis."
const SZ2 = Q[1 0 0; 0 1 0; 0 0 0]

"On-site ℤ₂ symmetry swapping |x⟩ ↔ |y⟩ while preserving |z⟩, parity charge, h, and o."
const SWAP_XY = Q[0 1 0; 1 0 0; 0 0 1]

"Cartesian spin-1 exchange S₁ · S₂ = -(G_x ⊗ G_x + G_y ⊗ G_y + G_z ⊗ G_z)."
const EXCHANGE = -(kron(GX, GX) + kron(GY, GY) + kron(GZ, GZ))

"Exact square (S₁ · S₂)^2 in the Cartesian basis."
const EXCHANGE_SQ = EXCHANGE * EXCHANGE

const _E_DIAG = [let M = zeros(Q, 3, 3); M[a, a] = 1; M end for a in 1:3]
const _S_OFF = [let M = zeros(Q, 3, 3); M[a, b] = 1; M[b, a] = 1; M end
    for (a, b) in ((1, 2), (1, 3), (2, 3))]

"Seed length (sites) of the coupled Ritz seeds; the doubled ring has 2n₀ = 12 sites."
const RITZ_N0 = 6

"Number of lowest levels bounded per real symmetry block at L = 12."
const RITZ_LEVELS = 12

"Grid for padding coupled seed defects so replays stay strictly below stored bounds."
const PAD = big(10)^8

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/SpinOneBLBQLargeD.jl", "certify.jl", "check.jl"))

"""
    blbq_largeD_model(lambda, D) -> RingModel

Cartesian-basis exact rational `RingModel` of the spin-1 BLBQ chain with single-ion anisotropy:
bond `S₁·S₂ - λ (S₁·S₂)^2`, on-site `D (S^z)^2`, with ℤ₂ parity charge `[1, 1, 0]` (`modulus = 2`),
on-site symmetry `SWAP_XY`, and trivial lattice reflection `ID3`.
"""
function blbq_largeD_model(lambda, D)
    lq, Dq = Q(lambda), Q(D)
    h = EXCHANGE - lq * EXCHANGE_SQ
    o = Dq * SZ2
    RingModel(3, h, o; charge = [1, 1, 0], modulus = 2,
        symmetries = [SWAP_XY], reflection = ID3,
        name = "Spin-1 BLBQ chain with single-ion anisotropy (lambda = $lambda, D = $D)")
end

"""
    blbq_largeD_rp(model, lambda) -> RPCertificate

Exact 10-factor rational reflection-positivity certificate of `blbq_largeD_model(lambda, D)`
for any rational `lambda ≥ 0` (zero shift, trivial reflection `F = I₃`).
"""
function blbq_largeD_rp(model::RingModel, lambda)
    lq = Q(lambda)
    lq >= 0 || throw(ArgumentError("lambda ≥ 0 required for reflection positivity"))
    factors = Matrix{Q}[GX, GY, GZ]
    weights = Q[1 + lq // 2, 1 + lq // 2, 1 + lq // 2]
    if lq > 0
        push!(factors, ID3)
        push!(weights, lq)
        append!(factors, _E_DIAG)
        append!(weights, fill(lq, 3))
        append!(factors, _S_OFF)
        append!(weights, fill(lq // 2, 3))
    end
    rp_certificate(model; factors, weights)
end
blbq_largeD_rp(lambda, D) = blbq_largeD_rp(blbq_largeD_model(lambda, D), lambda)

"""
    doubled_ring_bounds(lambda, D; howmany = RITZ_LEVELS, progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh-Ritz upper bounds on the lowest `howmany` levels of every real symmetry block
of the 12-site ring in the Cartesian basis.
"""
doubled_ring_bounds(lambda, D; howmany = RITZ_LEVELS, progress = false) =
    partial_ring_spectrum(blbq_largeD_model(lambda, D), 2 * RITZ_N0;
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
_tag(lambda, D) = "lam$(_rat_tag(lambda))_D$(_rat_tag(D))"
point_path(root, lambda, D) = joinpath(root, "results", "certificate_$(_tag(lambda, D)).json")
partial_spectrum_path(root, lambda, D) =
    joinpath(root, "results", "partial_spectrum_$(_tag(lambda, D)).json")

"""
    sz_basis_hamiltonian(lambda, D, L) -> Matrix{Float64}

Dense Hamiltonian on an L-site periodic ring built directly in the standard S^z basis
(|+1⟩, |0⟩, |-1⟩) for independent small-ring spectral cross-checks against the Cartesian model.
"""
function sz_basis_hamiltonian(lambda, D, L::Integer)
    r2 = 1 / sqrt(2.0)
    sx = Float64[0 r2 0; r2 0 r2; 0 r2 0]
    sy = ComplexF64[0 -r2*im 0; r2*im 0 -r2*im; 0 r2*im 0]
    sz = Float64[1 0 0; 0 0 0; 0 0 -1]
    id3 = Matrix{ComplexF64}(I, 3, 3)
    dot2 = real(kron(sx, sx) + kron(sy, sy) + kron(sz, sz))
    hbond = dot2 - Float64(lambda) * (dot2 * dot2)
    ons = Float64(D) * (sz * sz)
    N = 3^L
    H = zeros(Float64, N, N)
    for j in 0:(L - 1)
        jn = mod(j + 1, L)
        ops_o = [k == j ? ons : Matrix{Float64}(I, 3, 3) for k in 0:(L - 1)]
        H .+= foldl(kron, ops_o)
        if jn == j + 1
            parts = Matrix{Float64}[]
            k = 0
            while k < L
                if k == j
                    push!(parts, hbond)
                    k += 2
                else
                    push!(parts, Matrix{Float64}(I, 3, 3))
                    k += 1
                end
            end
            H .+= foldl(kron, parts)
        else
            # Wrap-around bond (L-1, 0) via basis permutation
            for s in 0:(N - 1)
                digits = reverse([mod(div(s, 3^(L - 1 - k)), 3) for k in 0:(L - 1)])
                # digits[1] is site L-1 (LSB), digits[L] is site 0 (MSB)
                a, b = digits[1], digits[L]
                col = a * 3 + b + 1
                for a2 in 0:2, b2 in 0:2
                    val = hbond[a2 * 3 + b2 + 1, col]
                    val == 0 && continue
                    s2 = s + (a2 - a) + (b2 - b) * 3^(L - 1)
                    H[s2 + 1, s + 1] += val
                end
            end
        end
    end
    return H
end

end
