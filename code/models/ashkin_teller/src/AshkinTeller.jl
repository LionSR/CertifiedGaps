"""
    AshkinTeller

The quantum Ashkin–Teller chain on a periodic ring of L two-qubit sites (d = 4):

    H_L = -∑_{j=1}^L (Z_{j,a} Z_{j+1,a} + Z_{j,b} Z_{j+1,b}
                      + λ Z_{j,a} Z_{j,b} Z_{j+1,a} Z_{j+1,b})
          - g ∑_{j=1}^L (X_{j,a} + X_{j,b} + λ X_{j,a} X_{j,b}),

with λ > 0 and transverse field g > 0. For 0 ≤ λ ≤ 1 the chain is Kramers–Wannier self-dual
with critical point g_c = 1 (central charge c = 1); at λ = 1 it is the 4-state quantum Potts
chain.

Applying the exact rational orthogonal involution W = (H ⊗ H)/2 (Hadamard on both qubits) to
every site swaps X ↔ Z, yielding the rotated frame (`ashkin_teller(λ, g)`):

    h = -(X_a X_{a'} + X_b X_{b'} + λ X_a X_b X_{a'} X_{b'}),
    o = -g (Z_a + Z_b + λ Z_a Z_b).

In this frame, exact reflection positivity holds over `Rational{BigInt}` with three real integer
factors C₁ = X ⊗ I, C₂ = I ⊗ X, C₃ = X ⊗ X and positive rational weights [1, 1, λ]:

    -h = C₁ ⊗ C₁ + C₂ ⊗ C₂ + λ C₃ ⊗ C₃.

Both qubit parities P_a = ∏ Z_{j,a} (`charge = [0, 1, 0, 1]`, `modulus = 2`) and
P_b = ∏ Z_{j,b} (`symmetries = [PARITY_B]`) are conserved, and lattice reflection
(`reflection = I`) makes every momentum block real symmetric.
"""
module AshkinTeller

using LinearAlgebra
using CertifiedGaps.RingModels: RingModel, rp_certificate

export ashkin_teller, physical_ashkin_teller, ashkin_teller_rp, physical_ashkin_teller_rp,
    site_hadamard, PARITY_B, POINTS, SOURCES, point_path, BRIDGE_LENGTHS, finite_bridge

const PAULI_I = Rational{BigInt}[1 0; 0 1]
const PAULI_X = Rational{BigInt}[0 1; 1 0]
const PAULI_Z = Rational{BigInt}[1 0; 0 -1]

"On-site b-qubit parity Z_b = I ⊗ Z (exact Z₂ symmetry commuting with a-qubit parity)."
const PARITY_B = Diagonal(Int[1, -1, 1, -1]) |> Matrix

"Exact rational orthogonal Hadamard involution W = (H ⊗ H)/2 on one two-qubit site."
function site_hadamard()
    H = Rational{BigInt}[1 1; 1 -1]
    return kron(H, H) .// 2
end

# Basis ordering: kron(qubit_a, qubit_b), so index (a, b) ∈ {(0,0),(0,1),(1,0),(1,1)}.
# Note: Z_a = Z ⊗ I has eigenvalues [+1, +1, -1, -1] (charge [0, 0, 1, 1]),
#       Z_b = I ⊗ Z has eigenvalues [+1, -1, +1, -1] (PARITY_B = diag(1, -1, 1, -1)).

"Physical-frame Ashkin–Teller RingModel at coupling λ and transverse field g."
function physical_ashkin_teller(λ, g)
    λ, g = Rational{BigInt}(λ), Rational{BigInt}(g)
    Za = kron(PAULI_Z, PAULI_I)
    Zb = kron(PAULI_I, PAULI_Z)
    Zab = kron(PAULI_Z, PAULI_Z)
    Xa = kron(PAULI_X, PAULI_I)
    Xb = kron(PAULI_I, PAULI_X)
    Xab = kron(PAULI_X, PAULI_X)
    bond = -(kron(Za, Za) + kron(Zb, Zb) + λ * kron(Zab, Zab))
    onsite = -g * (Xa + Xb + λ * Xab)
    return RingModel(4, bond, onsite; reflection = Matrix{Int}(I, 4, 4),
        name = "Quantum Ashkin-Teller chain, physical (λ = $λ, g = $g)")
end

"Hadamard-rotated Ashkin–Teller RingModel at coupling λ and transverse field g."
function ashkin_teller(λ, g)
    λ, g = Rational{BigInt}(λ), Rational{BigInt}(g)
    Xa = kron(PAULI_X, PAULI_I)
    Xb = kron(PAULI_I, PAULI_X)
    Xab = kron(PAULI_X, PAULI_X)
    Za = kron(PAULI_Z, PAULI_I)
    Zb = kron(PAULI_I, PAULI_Z)
    Zab = kron(PAULI_Z, PAULI_Z)
    bond = -(kron(Xa, Xa) + kron(Xb, Xb) + λ * kron(Xab, Xab))
    onsite = -g * (Za + Zb + λ * Zab)
    return RingModel(4, bond, onsite;
        charge = [0, 0, 1, 1], modulus = 2,
        symmetries = [PARITY_B], reflection = Matrix{Int}(I, 4, 4),
        name = "Quantum Ashkin-Teller chain (λ = $λ, g = $g)")
end

"Exact rational RP certificate −h = (X⊗I)⊗(X⊗I) + (I⊗X)⊗(I⊗X) + λ (X⊗X)⊗(X⊗X)."
function ashkin_teller_rp(model::RingModel, λ)
    λ = Rational{BigInt}(λ)
    λ > 0 || throw(ArgumentError("λ must be positive, got $λ"))
    Xa = kron(PAULI_X, PAULI_I)
    Xb = kron(PAULI_I, PAULI_X)
    Xab = kron(PAULI_X, PAULI_X)
    return rp_certificate(model; factors = [Xa, Xb, Xab], weights = [1, 1, λ])
end

"Exact rational RP certificate in the physical frame −h = (Z⊗I)⊗(Z⊗I) + (I⊗Z)⊗(I⊗Z) + λ(Z⊗Z)⊗(Z⊗Z)."
function physical_ashkin_teller_rp(model::RingModel, λ)
    λ = Rational{BigInt}(λ)
    λ > 0 || throw(ArgumentError("λ must be positive, got $λ"))
    Za = kron(PAULI_Z, PAULI_I)
    Zb = kron(PAULI_I, PAULI_Z)
    Zab = kron(PAULI_Z, PAULI_Z)
    return rp_certificate(model; factors = [Za, Zb, Zab], weights = [1, 1, λ])
end

include("points.jl")

"Model-local sources pinned by every certificate (`src/points.jl` is unpinned)."
const SOURCES = (dirs = (), files = ("src/AshkinTeller.jl", "certify.jl", "check.jl"))

"Even ring lengths below n₀ = 4 covered by `finite_bridge` (extends bounds to every even L ≥ 2)."
const BRIDGE_LENGTHS = [2]

_tag(x) = "$(numerator(x))_$(denominator(x))"

"Certificate file path for (λ, g) (results/certificate_lam<λ>_g<g>.json)."
point_path(root, λ, g) = joinpath(root, "results", "certificate_lam$(_tag(λ))_g$(_tag(g)).json")

using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure

"Verified spectral gap enclosures on `BRIDGE_LENGTHS` (L = 2), rounded outward to 10⁻¹⁵."
function finite_bridge(λ, g)
    map(BRIDGE_LENGTHS) do L
        lo, hi = spectral_gap_enclosure(verified_ring_spectrum(ashkin_teller(λ, g), L))
        grid = big(10)^15
        lo, hi = floor(BigInt, lo * grid) // grid, ceil(BigInt, hi * grid) // grid
        Dict{String,Any}("L" => L, "gap_lower" => string(lo), "gap_upper" => string(hi),
            "gap_lower_decimal" => Float64(lo, RoundDown))
    end
end

end
