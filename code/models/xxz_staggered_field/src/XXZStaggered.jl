"""
    XXZStaggered

The spin-1/2 XXZ chain in a staggered longitudinal field on a periodic ring of even length L:

    H_L = ∑_{j=1}^L (S_j^x S_{j+1}^x + S_j^y S_{j+1}^y + Δ S_j^z S_{j+1}^z)
          - h ∑_{j=1}^L (-1)^j S_j^z,

with anisotropy Δ > 0 and staggered field h > 0 (lengths L count sites).

Applying the π rotation U = e^{iπ S^y} = 2iS^y to every odd site on an even ring transforms
the staggered field to a uniform field o = -h S^z and the bond to

    h_rot = -(S^x ⊗ S^x + J ⊗ J + Δ S^z ⊗ S^z),    J = i S^y.

For every rational Δ > 0, exact reflection positivity holds over `Rational{BigInt}` with real
factors C = [S^x, J, S^z], positive weights [1, 1, Δ], real diagonal o = -h S^z, and F = I.
For seed spectra, two-site blocking (`BLOCKING`) conserves the U(1) cell charge q = S_a^z - S_b^z
(minus the physical S^z of the cell), reducing the 16-site ring to blocks of at most 1,620 states.
"""
module XXZStaggered

using LinearAlgebra
using CertifiedGaps.RingModels: RingModel, cell_model, rp_certificate, is_frame_change
using CertifiedGaps.Spins: exact_spin_half
using CertifiedGaps.VerifiedSpectra: verified_ring_spectrum, spectral_gap_enclosure

export X, J, Z, I2, U_ODD, physical_bond, rotated_bond, physical_cell_model, site_model,
    site_rp, BLOCKING, POINTS, SOURCES, point_path, finite_bridge

# Spin-1/2 matrices X = S^x, J = iS^y (real antisymmetric), Z = S^z, identity I2.
const X, J, Z, I2 = let S = exact_spin_half(Rational{BigInt}); (S.x, S.iy, S.z, S.id) end

"The π rotation about y, U = 2iS^y = e^{iπS^y}, applied to every odd site."
const U_ODD = 2J

"Physical XXZ bond S^x⊗S^x - J⊗J + Δ S^z⊗S^z."
function physical_bond(Δ)
    Δ = Rational{BigInt}(Δ)
    return kron(X, X) - kron(J, J) + Δ * kron(Z, Z)
end

"Rotated XXZ bond -(S^x⊗S^x + J⊗J + Δ S^z⊗S^z) (conjugated by U_ODD on one endpoint)."
function rotated_bond(Δ)
    Δ = Rational{BigInt}(Δ)
    return -(kron(X, X) + kron(J, J) + Δ * kron(Z, Z))
end

"One-site rotated-frame RingModel at anisotropy Δ > 0 and staggered field h > 0."
function site_model(Δ, h)
    Δ, h = Rational{BigInt}(Δ), Rational{BigInt}(h)
    return RingModel(2, rotated_bond(Δ), -h * Z;
        charge = [0, 1], modulus = 2, reflection = I2,
        name = "spin-1/2 XXZ chain, staggered field (Δ = $Δ, h = $h), rotated frame")
end

"Physical two-site cell RingModel (even rings) for exact frame-change verification."
function physical_cell_model(Δ, h)
    Δ, h = Rational{BigInt}(Δ), Rational{BigInt}(h)
    hb = physical_bond(Δ)
    # Odd site (site 1 in cell): +h S^z; even site (site 2 in cell): -h S^z
    # (matching -h ∑ (-1)^j S_j^z with j = 1 odd, j = 2 even).
    onsite = hb + h * kron(Z, I2) - h * kron(I2, Z)
    bond = kron(I2, hb, I2)
    return RingModel(4, bond, onsite;
        charge = [1, 0, 0, -1], modulus = 0,
        name = "spin-1/2 XXZ chain, staggered field (Δ = $Δ, h = $h), physical 2-site cell")
end

"Exact rational RP certificate −h_rot = S^x⊗S^x + J⊗J + Δ S^z⊗S^z."
function site_rp(model::RingModel, Δ)
    Δ = Rational{BigInt}(Δ)
    Δ > 0 || throw(ArgumentError("Δ must be positive, got $Δ"))
    return rp_certificate(model; factors = [X, J, Z], weights = [1, 1, Δ])
end

"Two-site U(1) blocking for seed spectra: cell charge q = S_a^z - S_b^z."
const BLOCKING = (; cell = 2, charge = [0, 1, -1, 0], modulus = 0)

include("points.jl")

"Model-local sources pinned by every certificate (`src/points.jl` is unpinned)."
const SOURCES = (dirs = (), files = ("src/XXZStaggered.jl", "certify.jl", "check.jl"))

_tag(x) = "$(numerator(x))_$(denominator(x))"

"Certificate file path for (Δ, h) (results/certificate_D<Δ>_h<h>.json)."
point_path(root, Δ, h) = joinpath(root, "results", "certificate_D$(_tag(Δ))_h$(_tag(h)).json")

"Verified spectral gap enclosures on even ring lengths `lengths` (using 2-site U(1) blocking)."
function finite_bridge(Δ, h, lengths)
    cell = cell_model(site_model(Δ, h), BLOCKING.cell;
        charge = BLOCKING.charge, modulus = BLOCKING.modulus)
    map(lengths) do L
        L % 2 == 0 || throw(ArgumentError("bridge length must be even, got $L"))
        lo, hi = spectral_gap_enclosure(verified_ring_spectrum(cell, L ÷ 2))
        grid = big(10)^15
        lo, hi = floor(BigInt, lo * grid) // grid, ceil(BigInt, hi * grid) // grid
        Dict{String,Any}("L" => L, "gap_lower" => string(lo), "gap_upper" => string(hi),
            "gap_lower_decimal" => Float64(lo, RoundDown))
    end
end

end
