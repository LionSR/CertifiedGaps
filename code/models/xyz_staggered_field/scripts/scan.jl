# Floating-point diagnostic scan for spin-1/2 XYZ chain in a staggered field at n₀ = 6 (L = 6, 12).
# Diagnostic only; not a certificate.
using CertifiedGaps, LinearAlgebra
using CertifiedGaps.RingModels
using CertifiedGaps.VerifiedSpectra: float_ring_spectrum
using CertifiedGaps.Spins: exact_spin_half
using CertifiedGaps.Recurrence: gap_bound

BLAS.set_num_threads(1)

const X, J, Z, I2 = let S = exact_spin_half(Rational{BigInt}); (S.x, S.iy, S.z, S.id) end

function site_model(Jx, Jy, Jz, h)
    bond = -(Jx * kron(X, X) + Jy * kron(J, J) + Jz * kron(Z, Z))
    return RingModel(2, bond, -h * Z; charge = [0, 1], modulus = 2, reflection = I2,
        name = "spin-1/2 XYZ staggered ($Jx, $Jy, $Jz, $h)")
end

function logZ(E::Vector{Float64}, β::Float64)
    e0 = E[1]
    return -β * e0 + log(sum(exp(-β * (e - e0)) for e in E))
end

function scan_point(Jx, Jy, Jz, h; n0 = 6, betas = 2:1//4:16)
    m = site_model(Jx, Jy, Jz, h)
    E1 = sort!(float_ring_spectrum(m, n0).E)
    E2 = sort!(float_ring_spectrum(m, 2n0).E)
    gap12 = E2[2] - E2[1]
    best = (bound = 0.0, β0 = 0//1, εs = 1.0, εt = 1.0)
    for β0 in betas
        β = Float64(β0)
        l1 = logZ(E1, β)
        l2 = logZ(E2, β)
        l2_2 = logZ(E2, 2β)
        εs = 1.0 - exp(l2 - 2l1)
        εt = 1.0 - exp(l2_2 - 2l2)
        if εs > 0 && εt > 0 && εs < 0.127 && εt < 0.127
            b = gap_bound(εs, εt, β)
            if isfinite(b) && b > best.bound
                best = (bound = b, β0 = β0, εs = εs, εt = εt)
            end
        end
    end
    println("Jx=$Jx Jy=$Jy Jz=$Jz h=$h | gap12=$(round(gap12; digits=4)) | ",
        "β0=$(best.β0) bound=$(round(best.bound; digits=6)) ",
        "εs=$(round(best.εs; sigdigits=3)) εt=$(round(best.εt; sigdigits=3))")
    flush(stdout)
end

const CANDIDATES = [
    (1//1, 1//2, 0//1, 1//1),
    (1//1, 1//2, 0//1, 3//4),
    (1//1, 1//2, 0//1, 1//2),
    (1//1, 1//2, 0//1, 3//8),
    (1//1, 1//2, 0//1, 1//4),
    (1//1, 1//2, 1//2, 1//1),
    (1//1, 1//2, 1//2, 3//4),
    (1//1, 1//2, 1//2, 1//2),
    (1//1, 1//2, 1//2, 3//8),
    (1//1, 1//2, 1//2, 1//4),
    (1//1, 1//2, 2//1, 1//2),
    (1//1, 1//2, 2//1, 1//4),
    (1//1, 1//2, 2//1, 1//8),
    (1//1, 1//2, 2//1, 1//16),
    (1//1, 1//2, 2//1, 1//32),
    (1//1, 1//2, 3//1, 1//2),
    (1//1, 1//2, 3//1, 1//4),
    (1//1, 1//2, 3//1, 1//8),
    (1//1, 1//2, 3//1, 1//16),
    (1//1, 1//2, 3//1, 1//32),
]

for (Jx, Jy, Jz, h) in CANDIDATES
    scan_point(Jx, Jy, Jz, h; betas = 2:1//4:24)
end
