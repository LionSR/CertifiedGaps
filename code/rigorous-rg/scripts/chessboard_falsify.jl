# Floating-point falsification test (not a proof) of the truncation inequality
#     z_P - z_Q ≤ z ≤ z_P + z_Q,     z_X = Z_X^{1/V},
# for random real tensors A[l,r,u,d] that are symmetric under l↔r and under u↔d (entries of
# both signs). Two copies are stacked into B; X ∈ {1, P, Q} is put on every doubled horizontal
# bond, with P a random projector commuting with the layer swap; Z_X is the exact contraction on
# a torus of Lx × Ly coarse sites. Also reports how much the Hilbert–Schmidt bound ‖Q B Q‖
# overestimates z_Q.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/chessboard_falsify.jl trials [Lx Ly χ]
using LinearAlgebra, Random, Printf

"Symmetric under l↔r and u↔d, entries of both signs, column transfer matrix not positive."
function random_symmetric_tensor(χ)
    A = randn(χ, χ, χ, χ)
    A = A + permutedims(A, (2, 1, 3, 4))
    A + permutedims(A, (1, 2, 4, 3))
end

"""A[l,r,u,d] = Σ_s v_s[l] v_s[r] g_s[u] g_s[d] with v of both signs and g entrywise positive:
symmetric under both reflections, and the column transfer matrix is Σ (positive weight) |v⟩⟨v|,
hence positive semidefinite (reflection positive across a column of sites)."""
function random_rp_tensor(χ; terms=3)
    A = zeros(χ, χ, χ, χ)
    for _ in 1:terms
        v, g = randn(χ), rand(χ) .+ 0.05
        for l in 1:χ, r in 1:χ, u in 1:χ, d in 1:χ
            A[l, r, u, d] += v[l] * v[r] * g[u] * g[d]
        end
    end
    A
end

random_tensor(χ) = get(ENV, "TENSOR", "rp") == "rp" ? random_rp_tensor(χ) : random_symmetric_tensor(χ)

function stacked(A)
    χ = size(A, 1)
    B = zeros(χ * χ, χ * χ, χ, χ)
    for l1 in 1:χ, l2 in 1:χ, r1 in 1:χ, r2 in 1:χ, u in 1:χ, d in 1:χ
        B[(l2-1)*χ+l1, (r2-1)*χ+r1, u, d] = sum(A[l1, r1, u, m] * A[l2, r2, m, d] for m in 1:χ)
    end
    B
end

"Random projector of the given rank commuting with the layer swap on the doubled bond."
function swap_projector(χ, rank)
    N = χ * χ
    S = zeros(N, N)
    for l1 in 1:χ, l2 in 1:χ
        S[(l2-1)*χ+l1, (l1-1)*χ+l2] = 1
    end
    e = eigen(Symmetric(S))
    cols = Vector{Float64}[]
    for sgn in (1, -1)
        U = e.vectors[:, findall(x -> abs(x - sgn) < 1e-8, e.values)]
        Qr = Matrix(qr(randn(size(U, 2), size(U, 2))).Q)
        for k in 1:size(U, 2)
            push!(cols, U * Qr[:, k])
        end
    end
    W = hcat(shuffle(cols)[1:rank]...)
    W * W'
end

"Exact contraction of the Lx × Ly torus of T[l,r,u,d] with X inserted on every horizontal bond."
function torus(T, X, Lx, Ly)
    χv = size(T, 3)
    dim = χv^Lx
    Nmat = zeros(dim, dim)
    TX = [X * T[:, :, u, d] for u in 1:χv, d in 1:χv]
    for iu in 0:dim-1, id in 0:dim-1
        M = Matrix(1.0I, size(X)...)
        for x in 0:Lx-1
            M = M * TX[(iu ÷ χv^x) % χv + 1, (id ÷ χv^x) % χv + 1]
        end
        Nmat[iu+1, id+1] = tr(M)
    end
    tr(Nmat^Ly), norm(Nmat - Nmat')
end

function main()
    trials = parse(Int, ARGS[1])
    Lx, Ly, χ = length(ARGS) > 1 ? parse.(Int, ARGS[2:4]) : (4, 2, 2)
    V = Lx * Ly
    worst, viol = -Inf, 0
    for t in 1:trials
        A = random_tensor(χ)
        B = stacked(A)
        P = swap_projector(χ, rand(1:χ*χ-1))
        Q = I - P
        Z, asym = torus(B, Matrix(1.0I, χ * χ, χ * χ), Lx, Ly)
        ZP, _ = torus(B, P, Lx, Ly)
        ZQ, _ = torus(B, Q, Lx, Ly)
        @assert asym < 1e-8 * max(1, abs(Z))
        (Z < 0 || ZP < -1e-9 || ZQ < -1e-9) && (@printf("negative Z: %g %g %g\n", Z, ZP, ZQ); viol += 1; continue)
        z, zP, zQ = Z^(1 / V), max(ZP, 0)^(1 / V), max(ZQ, 0)^(1 / V)
        ratio = abs(z - zP) / zQ
        worst = max(worst, ratio)
        ratio > 1 + 1e-9 && (viol += 1; @printf("VIOLATION: z = %.6f, z_P = %.6f, z_Q = %.6f\n", z, zP, zQ))
        if t <= 5
            hs = norm([Q * B[:, :, u, d] * Q for u in 1:χ, d in 1:χ])
            @printf("z = %.5f  z_P = %.5f  z_Q = %.5f  |z-z_P|/z_Q = %.3f   ‖QBQ‖ = %.5f\n", z, zP, zQ, ratio, hs)
        end
    end
    @printf("%d trials on a %d×%d coarse torus, χ = %d: %d violations, max |z - z_P|/z_Q = %.4f\n",
        trials, Lx, Ly, χ, viol, worst)
end

main()
