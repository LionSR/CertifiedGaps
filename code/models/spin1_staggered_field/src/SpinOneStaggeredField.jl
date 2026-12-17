# Spin-1 Heisenberg chain in a staggered magnetic field on top of the shared core:
#     H_L = Σ_j S_j · S_{j+1} - h Σ_j (-1)^j S_j^z,    S_j^2 = 2 I,    h > 0.
# Conjugating odd sites by the exact real symmetric involution R₁ = e^{iπ S^y} = antidiag(1, -1, 1)
# maps the staggered field to a uniform on-site term o = -h S^z and every bond to
#     h_rot = -(1/2 x⊗x + 1/2 a⊗a + S^z⊗S^z)
# with integer matrices x = √2 S^x, a = √2 i S^y, S^z (Spins.integer_spin_one). The rotated ring
# is one-site real reflection positive (F = I), conserves |S^z| mod 2, and has trivial lattice
# reflection (P = I), making every momentum block real symmetric.
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels, CertifiedGaps.GapCertificates, CertifiedGaps.Results
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum
using CertifiedGaps.RitzBounds: partial_ring_spectrum, write_partial_spectrum,
    read_partial_spectrum
using CertifiedGaps.Spins: integer_spin_one
using CertifiedGaps.ExactArithmetic: RationalBig, parse_rational

const ROOT = dirname(@__DIR__)

"Seed length n₀ in sites (lengths count sites: the unit cell of the rotated frame is one spin-1)."
const N0 = 6

"Defect padding added to coupled seeds so fresh LAPACK/Lanczos enclosures reproduce across hosts."
const PAD = big(1) // 10^8

# Integer spin-1 matrices in the S^z basis (|+1⟩, |0⟩, |-1⟩): x = √2 S^x, a = √2 i S^y, S^z, I₃.
const _S1 = integer_spin_one()
const X1 = RationalBig.(_S1.xp)
const A1 = RationalBig.(_S1.ap)
const Z1 = RationalBig.(_S1.sz)
const I3 = RationalBig.(_S1.id)

"Exact sublattice π-rotation about y, R₁ = e^{iπ S^y} = antidiag(1, -1, 1)."
const R1 = RationalBig[0 0 1; 0 -1 0; 1 0 0]

"Certified staggered fields `h => β₀` at coupled seed length `N0 = 6` (every even `L >= 6`)."
const SEEDS = [
    4 // 1 => 7 // 4,
    3 // 1 => 15 // 8,
    2 // 1 => 17 // 8,
    3 // 2 => 9 // 4,
    1 // 1 => 5 // 2,
    3 // 4 => 11 // 4,
    7 // 10 => 23 // 8,
]
const FIELDS = first.(SEEDS)
const SEED_MAP = Dict(SEEDS)

function _rat_tag(q::Rational)
    return denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))_$(denominator(q))"
end

"Path to the stored certificate JSON for staggered field `h`."
certificate_path(h) = joinpath(ROOT, "results", "certificate_h$(_rat_tag(h))_n6.json")

"Path to the stored 12-site Rayleigh-Ritz partial spectrum for staggered field `h`."
partial_spectrum_path(h) = joinpath(ROOT, "results", "partial_h$(_rat_tag(h))_L12.json")

"Physical spin-1 Heisenberg bond S·S = S^z⊗S^z + (1/2) x⊗x - (1/2) a⊗a."
physical_bond() = kron(Z1, Z1) + (1 // 2) * kron(X1, X1) - (1 // 2) * kron(A1, A1)

"Rotated bond -(S^z⊗S^z + (1/2) x⊗x + (1/2) a⊗a): physical bond conjugated by R₁ on one site."
rotated_bond() = -(kron(Z1, Z1) + (1 // 2) * kron(X1, X1) + (1 // 2) * kron(A1, A1))

"""
    verify_sublattice_rotation() -> Bool

Exact rational check that R₁ = e^{iπ S^y} is a real symmetric involution mapping the physical
Heisenberg bond to `rotated_bond()` when applied to either endpoint, and reversing `S^z`.
"""
function verify_sublattice_rotation()
    return R1' == R1 && R1 * R1 == I3 &&
           kron(R1, I3) * physical_bond() * kron(R1, I3) == rotated_bond() &&
           kron(I3, R1) * physical_bond() * kron(I3, R1) == rotated_bond() &&
           R1 * Z1 * R1 == -Z1
end

"""
    site_model(h) -> RingModel

One-site rotated-frame spin-1 ring: bond `-(S^z⊗S^z + (1/2) x⊗x + (1/2) a⊗a)` and uniform on-site
term `-h S^z`. Unitarily equivalent on every even ring to the physical staggered-field chain by
applying R₁ on odd sites. Conserves |S^z| mod 2 and lattice reflection (`reflection = I₃`), giving
real symmetric blocks in every momentum sector.
"""
function site_model(h)
    hh = RationalBig(h)
    return RingModel(3, rotated_bond(), -hh * Z1;
        charge = [1, 0, 1], modulus = 2, reflection = I3,
        name = "spin-1 Heisenberg, staggered field $hh, rotated frame")
end

"""
    site_rp(h) -> RPCertificate

Exact real reflection-positivity certificate (F = I):
    -h_rot = (1/2) x⊗x + (1/2) a⊗a + S^z⊗S^z,    o = -h S^z.
"""
site_rp(h) = rp_certificate(site_model(h); factors = [X1, A1, Z1],
    weights = RationalBig[1 // 2, 1 // 2, 1 // 1])

"Levels bounded per real symmetry block of the 12-site ring (8 in charge 0, 4 in charge 1)."
ritz_levels(label) = label["charge"] == 0 ? 8 : 4

"""
    doubled_ring_bounds(h; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh-Ritz upper bounds on the low eigenvalues of every real symmetry block of the
12-site ring (14 blocks, max dim 22,156) using deterministic Lanczos start vectors.
"""
doubled_ring_bounds(h; progress = false) = partial_ring_spectrum(site_model(h), 2N0;
    howmany = ritz_levels, dense_max = 1000, tol = 1e-8, krylovdim = 32, progress)

"Pad a defect upward by `PAD` on the 10⁻¹⁵ grid (a valid weakening)."
padded_defect(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15
