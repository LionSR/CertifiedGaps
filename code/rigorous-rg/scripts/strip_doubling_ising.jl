# Floating-point evaluation (not yet a certificate: Float64 linear algebra, no rounding control)
# of the two-sided bound for truncated transfer-matrix doubling on the 2D Ising model.
#
# Scheme. Stack the tensor A[l,r,u,d] on itself in the vertical direction only, and truncate the
# doubled horizontal bond with a projector P = W Wᵀ that commutes with the reflection of the
# two layers. This squares the row transfer matrix as a matrix-product operator. With Q = 1 - P
# and z = Z^{1/V} per coarse site, on a strip of k coarse rows (k even) and any width,
#       z_P - z_Q ≤ z ≤ z_P + z_Q,        z_Q ≥ 0.                     (*)
# Hypotheses of (*): the column transfer matrix (across a column of sites) is positive
# semidefinite, and the row transfer matrices with P or Q inserted are symmetric. The first is
# reflection positivity of the Ising weights and is preserved by the truncation (W† M W); the
# second holds because P commutes with the layer reflection. Stacking in the other direction is
# NOT covered: `chessboard_falsify.jl` exhibits counterexamples to (*) for tensors that are only
# reflection symmetric.
#
# Bounds on z_Q. For a symmetric row transfer matrix N_Q and even k, (Tr N_Q^k)^{1/k} is
# nonincreasing in k, so z_Q on k rows is at most z_Q on two rows; in infinite width that is
# sqrt(λ_max) of the two-row transfer matrix E_Q = Σ_{u,d} B_Q[d,u] ⊗ B_Q[u,d] (mode "strip2").
# The cruder bound z_Q ≤ ‖Q B Q‖_HS (mode "hs") is printed for comparison.
#
# After n doublings the strip has height 2^{n+1} (two coarse rows, periodic) and infinite width;
# the last level is contracted without truncation. The script prints the enclosure of ln Z / V
# and Onsager's value.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/strip_doubling_ising.jl χ n [β/β_c]
using LinearAlgebra, KrylovKit, Printf

include(joinpath(@__DIR__, "hotrg_bound_ising.jl"))   # ising_tensor, onsager

"Largest eigenvalue of X ↦ Σ_{u,d} S[u,d] X S[d,u]ᵀ, the two-row transfer matrix of slices S."
function two_row_lambda(S)
    N = size(S[1, 1], 1)
    χv = size(S, 1)
    op = X -> begin
        Y = zero(X)
        for u in 1:χv, d in 1:χv
            Y .+= S[u, d] * X * transpose(S[d, u])
        end
        Y
    end
    vals, _, info = eigsolve(op, Matrix(1.0I, N, N) ./ sqrt(N), 1, :LM; ishermitian=true,
        krylovdim=20, tol=1e-12, maxiter=300)
    abs(vals[1])
end

"""One vertical doubling with truncation to χmax. Returns the truncated tensor, the new
reflection signs, ‖Q B Q‖_HS and the two-row value sqrt(λ_max(E_Q)) of the discarded network."""
function double_vertical(A, dv, χmax)
    χh, χv = size(A, 1), size(A, 3)
    Am = reshape(A, χh * χh * χv, χv)
    Bm = reshape(permutedims(A, (3, 1, 2, 4)), χv, χh * χh * χv)
    B = permutedims(reshape(Am * Bm, χh, χh, χv, χh, χh, χv), (1, 4, 2, 5, 3, 6))
    N = χh * χh
    Bmat = reshape(B, N, N * χv * χv)
    ρ = Symmetric(Bmat * Bmat')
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
    keep = sortperm(vals; rev=true)[1:min(χmax, N)]
    W = hcat(vecs[keep]...)
    Q = I - W * W'
    T = reshape(B, N, N, χv, χv)
    Anew = zeros(length(keep), length(keep), χv, χv)
    SQ = Matrix{Matrix{Float64}}(undef, χv, χv)
    for u in 1:χv, d in 1:χv
        Anew[:, :, u, d] = W' * T[:, :, u, d] * W
        SQ[u, d] = Q * T[:, :, u, d] * Q
    end
    hs = sqrt(sum(norm(S)^2 for S in SQ))
    zq = length(keep) == N ? 0.0 : sqrt(two_row_lambda(SQ))
    Anew, signs[keep], hs, zq
end

function strip_main()
    χ = parse(Int, ARGS[1]); n = parse(Int, ARGS[2])
    βc = log(1 + sqrt(2)) / 2
    β = (length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 1.0) * βc
    A = ising_tensor(β)
    dv = ones(Int, 2)
    lognorm, qhs, qz = Float64[], Float64[], Float64[]
    for step in 1:n
        A, dv, hs, zq = double_vertical(A, dv, χ)
        s = norm(A)
        push!(lognorm, log(s)); push!(qhs, hs / s); push!(qz, zq / s)
        A ./= s
    end
    S = [A[:, :, u, d] for u in 1:2, d in 1:2]
    afinal = sqrt(two_row_lambda(S))
    f = onsager(β)
    for (name, qs) in (("strip2", qz), ("hs", qhs))
        lo = hi = afinal
        ok = true
        for j in n:-1:1
            if lo - qs[j] <= 0
                @printf("  [%s] bound lost at level %d: q = %.3e ≥ a = %.3e\n", name, j, qs[j], lo)
                ok = false
                break
            end
            lo, hi = sqrt(exp(lognorm[j]) * (lo - qs[j])), sqrt(exp(lognorm[j]) * (hi + qs[j]))
        end
        ok || continue
        @printf("  [%s] χ = %3d, height 2^%d, β/β_c = %.2f: ln Z/V ∈ [%.10f, %.10f], width %.2e, Onsager %.10f (%s)\n",
            name, χ, n + 1, β / βc, log(lo), log(hi), log(hi) - log(lo), f,
            log(lo) <= f <= log(hi) ? "inside" : "OUTSIDE")
    end
    @printf("  per-level z_Q/s (strip2): %s\n", join([@sprintf("%.1e", q) for q in qz], " "))
end

abspath(PROGRAM_FILE) == (@__FILE__) && strip_main()
