# Floating-point test (not a certificate) of a two-sided error bound for truncated HOTRG.
#
# Claim under test. Let B be the tensor obtained by stacking two reflection-symmetric tensors,
# P = W Wᵀ a projector on the doubled horizontal bond that commutes with the reflection, and
# Q = 1 - P. On a torus with even side lengths (powers of two), with z = Z^{1/V} per coarse site,
#     z_P - z_Q ≤ z ≤ z_P + z_Q,       0 ≤ z_Q ≤ ‖Q B Q‖_HS,
# where z_P is the truncated network (HOTRG) and z_Q the network with Q on every bond. The proof
# idea is a chessboard estimate: writing 1 = P + Q on each bond, every mixed term is bounded by
# the product of the homogeneous ones.
#
# The script runs HOTRG for the 2D Ising model on a 2^n × 2^n torus, propagates the interval
#     a_j² ∈ [a_{j+1} - q_{j+1}, a_{j+1} + q_{j+1}]
# backward from an exactly contracted 2×2 torus, and compares the resulting enclosure of
# ln Z / V with Onsager's value.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/hotrg_bound_ising.jl χ n [β/β_c]
using LinearAlgebra, Printf

function ising_tensor(β)
    M = [exp(β) exp(-β); exp(-β) exp(β)]
    W = sqrt(Symmetric(M))
    A = zeros(2, 2, 2, 2)
    for l in 1:2, r in 1:2, u in 1:2, d in 1:2, s in 1:2
        A[l, r, u, d] += W[s, l] * W[s, r] * W[s, u] * W[s, d]
    end
    A
end

"Onsager free energy per site, ln Z / V in the thermodynamic limit."
function onsager(β)
    k = 2 * sinh(2β) / cosh(2β)^2
    n = 200000
    s = 0.0
    for i in 1:n
        θ = (i - 0.5) * π / n
        s += log((1 + sqrt(1 - k^2 * sin(θ)^2)) / 2)
    end
    log(2 * cosh(2β)) + s / (2n)
end

"""One vertical HOTRG step. `A[l,r,u,d]`, `dv` the signs on the horizontal legs under the u↔d
reflection. Returns the truncated tensor, its new signs, and q = ‖Q B Q‖_HS."""
function merge_vertical(A, dv, χmax)
    χh, χv = size(A, 1), size(A, 3)
    # B[l1,l2,r1,r2,u,d] = Σ_m A[l1,r1,u,m] A[l2,r2,m,d]
    Am = reshape(permutedims(A, (1, 2, 3, 4)), χh * χh * χv, χv)          # (l1 r1 u), m
    Bm = reshape(permutedims(A, (3, 1, 2, 4)), χv, χh * χh * χv)          # m, (l2 r2 d)
    B = reshape(Am * Bm, χh, χh, χv, χh, χh, χv)                          # l1 r1 u l2 r2 d
    B = permutedims(B, (1, 4, 2, 5, 3, 6))                                # l1 l2 r1 r2 u d
    N = χh * χh
    Bmat = reshape(B, N, N * χv * χv)
    ρ = Symmetric(Bmat * Bmat')
    # Reflection on the doubled bond: swap the two layers and apply the signs.
    Sg = zeros(N, N)
    for l1 in 1:χh, l2 in 1:χh
        Sg[(l2-1)*χh+l1, (l1-1)*χh+l2] = dv[l1] * dv[l2]
    end
    es = eigen(Symmetric(Sg))
    vals, vecs, signs = Float64[], Vector{Vector{Float64}}(), Int[]
    for sgn in (1, -1)
        cols = findall(x -> abs(x - sgn) < 1e-8, es.values)
        isempty(cols) && continue
        U = es.vectors[:, cols]
        e = eigen(Symmetric(U' * ρ * U))
        for k in eachindex(e.values)
            push!(vals, e.values[k]); push!(vecs, U * e.vectors[:, k]); push!(signs, sgn)
        end
    end
    order = sortperm(vals; rev=true)
    keep = order[1:min(χmax, N)]
    W = hcat(vecs[keep]...)
    P = W * W'
    Q = I - P
    T = reshape(B, N, N, χv, χv)
    QBQ = similar(T)
    Anew = zeros(length(keep), length(keep), χv, χv)
    for u in 1:χv, d in 1:χv
        QBQ[:, :, u, d] = Q * T[:, :, u, d] * Q
        Anew[:, :, u, d] = W' * T[:, :, u, d] * W
    end
    Anew, signs[keep], norm(QBQ)
end

"Exact contraction of the 2×2 torus of the tensor A[l,r,u,d]."
function torus22(A)
    χh, χv = size(A, 1), size(A, 3)
    # Row of two sites: R[(u1 u2),(d1 d2)] = Σ_{a,b} A[a,b,u1,d1] A[b,a,u2,d2]
    R = zeros(χv * χv, χv * χv)
    for u1 in 1:χv, u2 in 1:χv, d1 in 1:χv, d2 in 1:χv
        R[(u2-1)*χv+u1, (d2-1)*χv+d1] = sum(A[:, :, u1, d1] .* transpose(A[:, :, u2, d2]))
    end
    tr(R * R)
end

function main()
    χ = parse(Int, ARGS[1]); n = parse(Int, ARGS[2])
    βc = log(1 + sqrt(2)) / 2
    β = (length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 1.0) * βc
    A = ising_tensor(β)
    dv, dh = ones(Int, 2), ones(Int, 2)   # signs on (l,r) under u↔d, and on (u,d) under l↔r
    lognorm = Float64[]                    # ln of the normalization removed at each level
    qs = Float64[]                         # q_j relative to the normalized tensor
    # 2(n-1) steps bring the 2^n × 2^n torus to 2 × 2, alternating directions.
    for step in 1:2(n-1)
        Anew, dnew, q = merge_vertical(A, dv, χ)
        s = norm(Anew)
        push!(lognorm, log(s)); push!(qs, q / s)
        # Rotate: the next merge is in the other direction.
        A = permutedims(Anew ./ s, (3, 4, 1, 2))
        dv, dh = dh, dnew
    end
    Z22 = torus22(A)
    # Backward interval propagation for the normalized per-site values a_j.
    lo = hi = Z22^(1 / 4)
    @printf("level %2d: a = %.12f (2×2 torus, exact contraction)\n", length(qs), lo)
    for j in length(qs):-1:1
        # a_{j-1}² ∈ [s (a_j - q), s (a_j + q)]
        lo - qs[j] > 0 || error("bound lost at level $j: q = $(qs[j]) ≥ a = $lo")
        lo, hi = sqrt(exp(lognorm[j]) * (lo - qs[j])), sqrt(exp(lognorm[j]) * (hi + qs[j]))
        true || continue
        @printf("level %2d: q/s = %.3e, ln a ∈ [%.10f, %.10f]\n", j - 1, qs[j], log(lo), log(hi))
    end
    f = onsager(β)
    @printf("χ = %d, torus 2^%d: ln Z/V ∈ [%.10f, %.10f], width %.3e\n", χ, n, log(lo), log(hi),
        log(hi) - log(lo))
    @printf("Onsager (infinite volume): %.10f; inside the enclosure: %s\n", f,
        log(lo) <= f <= log(hi))
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
