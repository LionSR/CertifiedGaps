# Two-leg 3-state quantum Potts ladder on top of the shared core:
#     H_L(g) = -Σ_j Σ_{m=1}^2 (Z_{j,m} Z_{j+1,m}^† + h.c.) - Σ_j (Z_{j,1} Z_{j,2}^† + h.c.)
#              - g Σ_j (X_{j,1} + X_{j,1}^† + X_{j,2} + X_{j,2}^†),    g > 0.
# Each unit cell is one two-qutrit rung (d = 9), so L and n₀ count rungs (N = 2L sites). In the
# physical computational basis, -h_bond = 2(C₁⊗I)² + 6(C₂⊗I)² + 2(I⊗C₁)² + 6(I⊗C₂)² (exact real
# symmetric RP, F = I) and 1 - τ o is entrywise nonnegative for g >= 0 and 0 <= τ <= 1/2, so the
# Trotter spatial transfer matrix factors as T_M = Aᴴ A ⪰ 0. This proves X_β ⪰ 0 and validates
# the odd seed length n₀ = 3 rungs (L = 3 complete + L = 6 sparse Ritz, every even L >= 4 rungs).
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: partial_ring_spectrum, write_partial_spectrum,
    read_partial_spectrum
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational

const ROOT = dirname(@__DIR__)
const N0 = 3
const PAD = big(1) // 10^8

const POSITIVE_TRANSFER =
    "nonnegative on-site Trotter matrix (1 - tau o >= 0 for g >= 0, 0 <= tau <= 1/2) and " *
    "diagonal-bond transfer factorization T_M = A^H A >= 0 " *
    "(Leaderboard.Models.TwoLegPotts3.hasSpatialMomentBoundsAll)"

const _C1 = Matrix(Diagonal(RationalBig[1, -1//2, -1//2]))
const _C2 = Matrix(Diagonal(RationalBig[0, 1//2, -1//2]))
const _XSUM = RationalBig[0 1 1; 1 0 1; 1 1 0]
const _I3 = RationalBig[1 0 0; 0 1 0; 0 0 1]
const _CONJ3 = RationalBig[1 0 0; 0 0 1; 0 1 0]

const F1 = kron(_C1, _I3)
const F2 = kron(_C2, _I3)
const F3 = kron(_I3, _C1)
const F4 = kron(_I3, _C2)
const BOND = -(2 * kron(F1, F1) + 6 * kron(F2, F2) + 2 * kron(F3, F3) + 6 * kron(F4, F4))
const RUNG_Z = -(2 * kron(_C1, _C1) + 6 * kron(_C2, _C2))
const RUNG_X = kron(_XSUM, _I3) + kron(_I3, _XSUM)
const I9 = Matrix{RationalBig}(I, 9, 9)

"Leg-exchange involution swapping leg 1 and leg 2: (a, b) ↦ (b, a)."
const LEG_SWAP = Matrix{RationalBig}(swap_matrix(3))

"Simultaneous charge-conjugation involution swapping |1⟩ ↔ |2⟩ on both legs."
const CHARGE_CONJ = kron(_CONJ3, _CONJ3)

"Certified transverse fields `g => β₀` at odd seed length `N0 = 3` rungs (every even `L >= 4`)."
const SEEDS = [
    8 // 1  => 5 // 16,
    7 // 1  => 3 // 8,
    6 // 1  => 7 // 16,
    5 // 1  => 9 // 16,
    9 // 2  => 5 // 8,
    17 // 4 => 5 // 8,
]
const FIELDS = first.(SEEDS)
const SEED_MAP = Dict(SEEDS)

function _rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

certificate_path(g) = joinpath(ROOT, "results", "certificate_g$(_rat_tag(g))_n3.json")
partial_spectrum_path(g) = joinpath(ROOT, "results", "partial_g$(_rat_tag(g))_L6.json")

"""
    potts_ladder_model(g) -> RingModel

Physical-basis two-leg 3-state Potts ladder (`d = 9`). Carries commuting on-site Z₂ symmetries
`LEG_SWAP` and `CHARGE_CONJ` and trivial lattice reflection (`reflection = I₉`), splitting the
6-rung (12-site) ring into 16 real symmetric blocks of dimension at most 11,500.
"""
function potts_ladder_model(g)
    gg = RationalBig(g)
    return RingModel(9, BOND, RUNG_Z - gg * RUNG_X;
        symmetries = [LEG_SWAP, CHARGE_CONJ], reflection = I9,
        name = "two-leg 3-state Potts ladder (g=$gg)")
end

"Exact rational real reflection-positivity certificate in the physical basis (F = I)."
potts_ladder_rp(g) = rp_certificate(potts_ladder_model(g);
    factors = [F1, F2, F3, F4], weights = [2 // 1, 6 // 1, 2 // 1, 6 // 1])

"Levels bounded per real symmetry block of the 6-rung ring."
ritz_levels(label) = label["parities"] == [1, 1] ? 24 : 12

"Rigorous Rayleigh-Ritz upper bounds on every real symmetry block of the 6-rung ring."
doubled_ring_bounds(g; progress = false) = partial_ring_spectrum(potts_ladder_model(g), 2N0;
    howmany = ritz_levels, dense_max = 1000, tol = 1e-8, krylovdim = 48, progress)

"Pad a defect upward by `PAD` on the 10⁻¹⁵ grid (a valid weakening)."
padded_defect(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15
