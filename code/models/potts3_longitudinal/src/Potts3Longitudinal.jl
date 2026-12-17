"""
    Potts3Longitudinal

Certified uniform spectral gaps for the periodic 3-state quantum Potts chain in transverse field
`g >= 0` and longitudinal symmetry-breaking field `h > 0`:

    H_L(g, h) = -Σ_{j=1}^L (Z_j Z_{j+1}^† + Z_j^† Z_{j+1})
                - g Σ_{j=1}^L (X_j + X_j^†)
                - h Σ_{j=1}^L (Z_j + Z_j^†)

on a ring of `L` sites (local dimension `d = 3`).

In the physical computational basis `|0⟩, |1⟩, |2⟩`, exact reflection positivity holds with no
frame change and trivial internal reflection `F = I_3`:

    -h_bond = 3 δ_{σ_j, σ_{j+1}} - 1 = 2 C_1 ⊗ C_1 + 6 C_2 ⊗ C_2,

with `C_1 = diag(1, -1/2, -1/2)` and `C_2 = diag(0, 1/2, -1/2)`, and real symmetric on-site term
`o = -g (X + X^†) - h (Z + Z^†)` where `X + X^† = J_3 - I_3` and `Z + Z^† = diag(2, -1, -1)`.
"""
module Potts3Longitudinal

using LinearAlgebra
using CertifiedGaps, CertifiedGaps.Results, CertifiedGaps.RingModels
using CertifiedGaps.GapCertificates: certify_point, check_point

BLAS.set_num_threads(1)
get_zero_subnormals() && error("flush-to-zero is enabled; enclosures assume gradual underflow")

const ROOT = normpath(joinpath(@__DIR__, ".."))

const C1 = Matrix(Diagonal(Rational{Int}[1, -1//2, -1//2]))
const C2 = Matrix(Diagonal(Rational{Int}[0, 1//2, -1//2]))
const BOND = -(2 * kron(C1, C1) + 6 * kron(C2, C2))
const XSUM = Rational{Int}[0 1 1; 1 0 1; 1 1 0]
const ZSUM = Rational{Int}[2 0 0; 0 -1 0; 0 0 -1]
const ID3  = Rational{Int}[1 0 0; 0 1 0; 0 0 1]

"Certified parameter points `(g, h, n0, beta0)` (all complete verified n0 = 4 spectra)."
const POINTS = [
    (g = 1//2, h = 1//1, n0 = 4, beta0 = 17//8),
    (g = 1//2, h = 1//2, n0 = 4, beta0 = 9//4),
    (g = 1//2, h = 1//4, n0 = 4, beta0 = 27//8),
    (g = 1//2, h = 1//8, n0 = 4, beta0 = 11//2),
    (g = 3//4, h = 1//1, n0 = 4, beta0 = 7//4),
    (g = 3//4, h = 1//2, n0 = 4, beta0 = 15//8),
    (g = 3//4, h = 1//4, n0 = 4, beta0 = 5//2),
    (g = 3//4, h = 1//8, n0 = 4, beta0 = 31//8),
    (g = 1//1, h = 1//1, n0 = 4, beta0 = 3//2),
    (g = 1//1, h = 1//2, n0 = 4, beta0 = 13//8),
    (g = 1//1, h = 1//4, n0 = 4, beta0 = 17//8),
    (g = 1//1, h = 1//8, n0 = 4, beta0 = 27//8),
    (g = 3//2, h = 1//1, n0 = 4, beta0 = 5//4),
    (g = 3//2, h = 1//2, n0 = 4, beta0 = 11//8),
    (g = 3//2, h = 1//4, n0 = 4, beta0 = 15//8),
    (g = 2//1, h = 1//1, n0 = 4, beta0 = 9//8),
    (g = 2//1, h = 1//2, n0 = 4, beta0 = 5//4),
    (g = 2//1, h = 1//4, n0 = 4, beta0 = 11//8),
    (g = 2//1, h = 1//8, n0 = 4, beta0 = 11//8),
]

str(x::Rational) = string(numerator(x), "//", denominator(x))
tag(x::Rational) = denominator(x) == 1 ? string(numerator(x)) :
    string(numerator(x), "_", denominator(x))
yaml_rat(x::Rational) = denominator(x) == 1 ? string(numerator(x)) :
    string(numerator(x), "/", denominator(x))

"Physical-basis `RingModel` with exact translation and lattice-reflection symmetry."
function model(g::Rational, h::Rational)
    RingModel(3, BOND, -g * XSUM - h * ZSUM;
        reflection = ID3,
        name = "3-state Potts chain, g = $(str(g)), h = $(str(h)), physical basis")
end

"Exact rational RP certificate `-h = 2 C_1 ⊗ C_1 + 6 C_2 ⊗ C_2` in the physical basis."
rp(m::RingModel) = rp_certificate(m; factors = [C1, C2], weights = [2//1, 6//1])

certificate_path(g::Rational, h::Rational, n0::Int = 4) =
    joinpath(ROOT, "results", "certificate_g$(tag(g))_h$(tag(h))_n$(n0).json")
summary_path() = joinpath(ROOT, "results", "summary.json")

function point_spec(pt)
    m = model(pt.g, pt.h)
    kw = (;
        n0 = pt.n0,
        β0 = pt.beta0,
        params = Dict("g" => pt.g, "h" => pt.h),
        model_dir = ROOT,
        rp = rp(m),
    )
    return m, kw
end

function certify(pt; progress = false)
    m, kw = point_spec(pt)
    record = Dict{String,Any}("frame" => "physical computational basis (no basis change)")
    return certify_point(certificate_path(pt.g, pt.h, pt.n0), m; kw..., record, progress)
end

function check(pt; full = false)
    m, kw = point_spec(pt)
    path = certificate_path(pt.g, pt.h, pt.n0)
    res = check_point(path, m; kw..., spectra = full)
    return res, read_result(path)
end

function write_summary(rows)
    data = Dict{String,Any}(
        "metadata" => model_metadata(ROOT, Dict("model" => "potts3_longitudinal")),
        "points" => rows,
    )
    write_result(summary_path(), data)
end

end
