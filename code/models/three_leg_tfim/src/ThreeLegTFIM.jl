# Three-leg transverse-field Ising ladder (open three-spin rungs) on top of the shared core:
#     H_L = -Σ_j Σ_{a=1}^3 Z_{j,a} Z_{j+1,a} - Σ_j (Z_{j,1} Z_{j,2} + Z_{j,2} Z_{j,3})
#           - g Σ_j Σ_{a=1}^3 X_{j,a},    g > 0.
# Each unit cell is one three-spin rung (d = 8), so L and n₀ count rungs (N = 3L spins). In the
# physical Z basis, -h_bond = Z₁⊗Z₁ + Z₂⊗Z₂ + Z₃⊗Z₃ (exact real symmetric RP, F = I) and o is
# stoquastic (off-diagonal entries <= 0 for g >= 0), so the Trotter spatial transfer matrix
# factors as T_M = Aᵀ A ⪰ 0, making the spatial transfer operator X_β positive semidefinite and
# allowing the odd seed length n₀ = 3 rungs (L = 3 complete + L = 6 sparse Ritz).
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: partial_ring_spectrum, write_partial_spectrum,
    read_partial_spectrum
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational

const ROOT = dirname(@__DIR__)

"Odd seed length n₀ = 3 rungs (9 and 18 spins; valid because X_β ⪰ 0, proved in Lean 4)."
const N0 = 3

"Defect padding added to coupled seeds so fresh LAPACK/Lanczos enclosures reproduce across hosts."
const PAD = big(1) // 10^8

"Justification string recorded in odd-seed certificates for `positive_transfer`."
const POSITIVE_TRANSFER =
    "stoquastic diagonal-bond Ising transfer matrix T_M = A^T A >= 0 " *
    "(Leaderboard.Models.ThreeLegIsing.hasSpatialMomentBoundsAll)"

# Exact integer Pauli operators on one three-spin rung (d = 8).
const _X = RationalBig[0 1; 1 0]
const _Z = RationalBig[1 0; 0 -1]
const _I2 = RationalBig[1 0; 0 1]

const Z1 = kron(_Z, kron(_I2, _I2))
const Z2 = kron(_I2, kron(_Z, _I2))
const Z3 = kron(_I2, kron(_I2, _Z))
const X1 = kron(_X, kron(_I2, _I2))
const X2 = kron(_I2, kron(_X, _I2))
const X3 = kron(_I2, kron(_I2, _X))
const I8 = Matrix{RationalBig}(I, 8, 8)

"Global spin-flip symmetry X₁ X₂ X₃ (exact permutation s ↦ 7 - s)."
const PARITY_X = kron(_X, kron(_X, _X))

"Leg reflection swapping leg 1 and leg 3: (s₁, s₂, s₃) ↦ (s₃, s₂, s₁)."
const LEG_REFL = let M = zeros(RationalBig, 8, 8)
    for s1 in 0:1, s2 in 0:1, s3 in 0:1
        M[4s3 + 2s2 + s1 + 1, 4s1 + 2s2 + s3 + 1] = 1
    end
    M
end

"Certified transverse fields `g => β₀` at odd seed length `N0 = 3` rungs (every even `L >= 4`)."
const SEEDS = [
    10 // 1 => 13 // 32,
    8 // 1 => 1 // 2,
    7 // 1 => 17 // 32,
    6 // 1 => 5 // 8,
    11 // 2 => 23 // 32,
    21 // 4 => 3 // 4,
]
const FIELDS = first.(SEEDS)
const SEED_MAP = Dict(SEEDS)

function _rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

"Path to the stored certificate JSON for transverse field `g`."
certificate_path(g) = joinpath(ROOT, "results", "certificate_g$(_rat_tag(g))_n3.json")

"Path to the stored 6-rung Rayleigh-Ritz partial spectrum for transverse field `g`."
partial_spectrum_path(g) = joinpath(ROOT, "results", "partial_g$(_rat_tag(g))_L6.json")

"""
    ladder_model(g) -> RingModel

Physical-basis three-leg TFIM ladder (`d = 8`, open three-spin rungs). Carries commuting on-site
Z₂ symmetries `PARITY_X` and `LEG_REFL` and trivial lattice reflection (`reflection = I₈`),
splitting the 6-rung (18-spin) ring into 16 real symmetric blocks of dimension at most 11,500.
"""
function ladder_model(g)
    gg = RationalBig(g)
    bond = -(kron(Z1, Z1) + kron(Z2, Z2) + kron(Z3, Z3))
    onsite = -(Z1 * Z2 + Z2 * Z3) - gg * (X1 + X2 + X3)
    return RingModel(8, bond, onsite;
        symmetries = [PARITY_X, LEG_REFL], reflection = I8,
        name = "three-leg TFIM ladder (g=$gg)")
end

"""
    ladder_rp(g) -> RPCertificate

Exact integer real reflection-positivity certificate in the physical basis (F = I):
    -h_bond = Z₁⊗Z₁ + Z₂⊗Z₂ + Z₃⊗Z₃,    o = -(Z₁Z₂ + Z₂Z₃) - g(X₁ + X₂ + X₃).
"""
ladder_rp(g) = rp_certificate(ladder_model(g); factors = [Z1, Z2, Z3])

"Levels bounded per real symmetry block of the 6-rung ring (16 in even-even sector, 8 elsewhere)."
ritz_levels(label) = label["parities"] == [1, 1] ? 16 : 8

"""
    doubled_ring_bounds(g; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh-Ritz upper bounds on the low eigenvalues of every real symmetry block of the
6-rung (18-spin) ring using deterministic Lanczos start vectors.
"""
doubled_ring_bounds(g; progress = false) = partial_ring_spectrum(ladder_model(g), 2N0;
    howmany = ritz_levels, dense_max = 1000, tol = 1e-8, krylovdim = 40, progress)

"Pad a defect upward by `PAD` on the 10⁻¹⁵ grid (a valid weakening)."
padded_defect(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15
