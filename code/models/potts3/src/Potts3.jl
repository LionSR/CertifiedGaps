"""
    Potts3

The 3-state quantum Potts chain on a periodic ring of L sites (d = 3):

    H_L = -∑_{j=1}^L (Z_j Z_{j+1}† + Z_j† Z_{j+1}) - g ∑_{j=1}^L (X_j + X_j†),

where Z = diag(1, ω, ω²) (ω = e^{2πi/3}) and X|a⟩ = |a + 1 mod 3⟩. In the real computational
basis {|0⟩, |1⟩, |2⟩}, the bond is diagonal, h = -(3 δ_{a,b} - 1), and the on-site term is
real symmetric, o = -g (X + X†) = -g (3 P_+ - I).

Exact reflection positivity holds directly in this physical basis without a frame change or
constant shift:

    -h = 2 C₁ ⊗ C₁ + 6 C₂ ⊗ C₂,

with real diagonal rational factors C₁ = diag(1, -1/2, -1/2) and C₂ = diag(0, 1/2, -1/2) and
positive weights [2, 6]. The on-site swap S₁₂ (|1⟩ ↔ |2⟩) is an exact Z₂ symmetry commuting
with the lattice reflection (P = I), which makes every momentum block of `RingModel` real
symmetric.
"""
module Potts3

using LinearAlgebra
using CertifiedGaps.RingModels: RingModel, rp_certificate

export potts3_bond, potts3_onsite, potts3, potts3_rp, SWAP12

"On-site swap |1⟩ ↔ |2⟩ (an exact real Z₂ symmetry of the 3-state Potts chain)."
const SWAP12 = [1 0 0; 0 0 1; 0 1 0]

"Exact rational bond h = -(Z ⊗ Z† + Z† ⊗ Z) = -(3 δ_{a,b} - 1) on C³ ⊗ C³."
function potts3_bond()
    B = zeros(Rational{BigInt}, 9, 9)
    for a in 0:2, b in 0:2
        idx = 3a + b + 1
        B[idx, idx] = a == b ? -2 : 1
    end
    return B
end

"Exact rational on-site term o = -g (X + X†) on C³."
function potts3_onsite(g::Rational)
    g = Rational{BigInt}(g)
    return -g .* Rational{BigInt}[0 1 1; 1 0 1; 1 1 0]
end
potts3_onsite(g::Integer) = potts3_onsite(Rational{BigInt}(g))

"The 3-state quantum Potts chain at transverse field g as a core `RingModel`."
function potts3(g)
    g = Rational{BigInt}(g)
    return RingModel(3, potts3_bond(), potts3_onsite(g);
        symmetries = [SWAP12], reflection = Matrix{Int}(I, 3, 3),
        name = "3-state quantum Potts chain (g = $g)")
end

"Exact rational RP certificate −h = 2 C₁ ⊗ C₁ + 6 C₂ ⊗ C₂ (no frame change, no constant shift)."
function potts3_rp(model::RingModel)
    C1 = Diagonal(Rational{BigInt}[1, -1//2, -1//2]) |> Matrix
    C2 = Diagonal(Rational{BigInt}[0, 1//2, -1//2]) |> Matrix
    return rp_certificate(model; factors = [C1, C2], weights = [2, 6])
end

end
