"""
    SpinOneXXZStaggered

Antiferromagnetic spin-1 XXZ chain in a staggered longitudinal field on a periodic ring of L
sites (d = 3) with anisotropy Δ ≥ 0 and staggered field h > 0:

    H_L = Σ_{j=1}^L (S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + Δ S_j^z S_{j+1}^z)
          - h Σ_{j=1}^L (-1)^j S_j^z.

In the S^z basis {|+1⟩, |0⟩, |-1⟩}, let X̃ = √2 S^x, Ã = i√2 S^y, and S^z = diag(1, 0, -1).
The exact orthogonal sublattice π-rotation R₁ = e^{iπ S^y} = antidiag(1, -1, 1) on every odd
site of an even ring maps H_L unitarily to the translation-invariant 1-site real RP ring:

    h_rot = -(1/2) X̃ ⊗ X̃ - (1/2) Ã ⊗ Ã - Δ S^z ⊗ S^z,    o_rot = -h S^z,

with trivial internal reflection F = I₃, zero constant shift, conserved mod-2 |S^z| parity
(`charge = [1, 0, 1]`, `modulus = 2`), and trivial lattice reflection `ID3` (14 real symmetric
blocks at L = 12, max dim 22,156).
"""
module SpinOneXXZStaggered

using LinearAlgebra
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.RingModels: RingModel, rp_certificate, cell_model, is_frame_change
using CertifiedGaps.RitzBounds: partial_ring_spectrum

export Q, ID3, XT, AT, SZ, ROT1, RITZ_N0, RITZ_LEVELS, PAD, SOURCES, POINTS,
    rotated_model, rotated_rp, physical_two_site_model, frame_identity,
    doubled_ring_bounds, point_path, partial_spectrum_path, padded

const Q = RationalBig

const ID3 = Matrix{Q}(I, 3, 3)
"Integer spin-1 matrices X̃ = √2 S^x, Ã = i√2 S^y, and S^z in the S^z basis."
const XT = Q[0 1 0; 1 0 1; 0 1 0]
const AT = Q[0 1 0; -1 0 1; 0 -1 0]
const SZ = Q[1 0 0; 0 0 0; 0 0 -1]

"Exact orthogonal sublattice π-rotation R₁ = e^{iπ S^y} = antidiag(1, -1, 1)."
const ROT1 = Q[0 0 1; 0 -1 0; 1 0 0]

"Coupled seed length (sites); doubled ring has 2n₀ = 12 sites (3¹² = 531,441 states)."
const RITZ_N0 = 6

"Number of low-lying levels bounded per symmetry block of the 12-site ring."
const RITZ_LEVELS = 10

"Valid upward defect pad (on the 10⁻¹⁵ grid) absorbing run-to-run LAPACK radius jitter."
const PAD = big(1) // 10^8
padded(ε) = ceil(BigInt, (ε + PAD) * big(10)^15) // big(10)^15

include("points.jl")

"""
Model-local sources pinned by every certificate (`src/points.jl` is deliberately outside
`SOURCES` so adding a point does not invalidate existing certificates).
"""
const SOURCES = (dirs = (), files = ("src/SpinOneXXZStaggered.jl", "certify.jl", "check.jl"))

"""
    rotated_model(Δ, h) -> RingModel

Rotated-frame 1-site exact rational `RingModel` with `charge = [1, 0, 1]` (`modulus = 2`) and
trivial lattice reflection `ID3`.
"""
function rotated_model(Δ, h)
    Δq, hq = Q(Δ), Q(h)
    hb = -(1 // 2) * kron(XT, XT) - (1 // 2) * kron(AT, AT) - Δq * kron(SZ, SZ)
    o = -hq * SZ
    RingModel(3, hb, o; charge = [1, 0, 1], modulus = 2, reflection = ID3,
        name = "Spin-1 XXZ chain in a staggered field (Δ = $Δ, h = $h, rotated)")
end

"""
    rotated_rp(model, Δ) -> RPCertificate

Exact rational RP certificate (F = I₃, zero shift) in the rotated 1-site frame for all Δ ≥ 0.
"""
function rotated_rp(model::RingModel, Δ)
    Δq = Q(Δ)
    Δq >= 0 || throw(ArgumentError("Δ ≥ 0 required for reflection positivity"))
    factors = Matrix{Q}[XT, AT]
    weights = Q[1 // 2, 1 // 2]
    if Δq > 0
        push!(factors, SZ)
        push!(weights, Δq)
    end
    rp_certificate(model; factors, weights)
end
rotated_rp(Δ, h) = rotated_rp(rotated_model(Δ, h), Δ)

"""
    physical_two_site_model(Δ, h) -> RingModel

Physical S^z-basis two-site cell model (even site a = 0 has -h S^z, odd site b = 1 has +h S^z)
used to verify the exact alternating sublattice rotation `W = I₃ ⊗ ROT1` on every even ring.
"""
function physical_two_site_model(Δ, h)
    Δq, hq = Q(Δ), Q(h)
    hpair = (1 // 2) * kron(XT, XT) - (1 // 2) * kron(AT, AT) + Δq * kron(SZ, SZ)
    o = hpair - hq * kron(SZ, ID3) + hq * kron(ID3, SZ)
    hb = zeros(Q, 81, 81)
    for a in 0:2, b in 0:2, c in 0:2, d in 0:2
        row = (3a + b) * 9 + (3c + d) + 1
        for bp in 0:2, cp in 0:2
            val = hpair[3b + c + 1, 3bp + cp + 1]
            if !iszero(val)
                col = (3a + bp) * 9 + (3cp + d) + 1
                hb[row, col] = val
            end
        end
    end
    RingModel(9, hb, o;
        name = "Spin-1 XXZ chain in a staggered field (Δ = $Δ, h = $h, physical 2-site)")
end

"""
    frame_identity(Δ, h) -> Bool

Exact rational check that `W = ID3 ⊗ ROT1` is orthogonal and maps `physical_two_site_model(Δ, h)`
onto `cell_model(rotated_model(Δ, h), 2)` on both intra-cell and inter-cell terms.
"""
function frame_identity(Δ, h)
    W = kron(ID3, ROT1)
    return is_frame_change(physical_two_site_model(Δ, h), cell_model(rotated_model(Δ, h), 2), W)
end

"""
    doubled_ring_bounds(Δ, h; progress = false) -> Vector{PartialBlock}

Rigorous Rayleigh-Ritz upper bounds on the lowest `RITZ_LEVELS` eigenvalues of every symmetry
block of the 12-site ring in the rotated frame.
"""
doubled_ring_bounds(Δ, h; progress = false) = partial_ring_spectrum(rotated_model(Δ, h), 2RITZ_N0;
    howmany = _ -> RITZ_LEVELS, dense_max = 1000, tol = 1e-8, krylovdim = 32, progress)

function _rat_tag(q)
    s = numerator(q) < 0 ? "m$(-numerator(q))" : "$(numerator(q))"
    return "$(s)_$(denominator(q))"
end
_tag(Δ, h) = "D$(_rat_tag(Δ))_h$(_rat_tag(h))"

"Certificate path results/certificate_D<Δ>_h<h>_n6.json."
point_path(root, Δ, h) = joinpath(root, "results", "certificate_$(_tag(Δ, h))_n6.json")

"Partial 12-site Ritz spectrum path results/partial_D<Δ>_h<h>_L12.json."
partial_spectrum_path(root, Δ, h) = joinpath(root, "results", "partial_$(_tag(Δ, h))_L12.json")

end
