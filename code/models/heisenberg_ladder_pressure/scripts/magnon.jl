# Optional floating-point search for the two tensors of the momentum trials: a background tensor
# with exact virtual charges and one real insertion of charge one. Nothing here is trusted; the
# certificate uses the stored tensors and `Momenta` bounds their energies on the finite rings.
# The construction follows code/models/spin1_all_lengths/scripts/magnon.jl, for a cell with d
# states.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/scripts/magnon.jl Jperp_1 32 0.2 <new file>
#
# The arguments are the source point, the number of virtual states kept (a multiplet boundary of
# the Schmidt spectrum), the momentum offset from π of the optimization, and the output path.
include(joinpath(@__DIR__, "..", "..", "heisenberg_ladder_lifted_seed", "src",
    "LadderLiftedSeed.jl"))
using .LadderLiftedSeed: POINTS, couplings, read_trial
using CertifiedGaps.Results: write_result
using LinearAlgebra

transfer(A, W) = sum(a * W * a' for a in A)

# Least squares for [Q, A^s] = m_s A^s with Tr Q = 0; the entries that the integer charges
# forbid are discarded after the virtual generator is diagonalized.
function charge_basis(A, m)
    w = size(A[1], 1)
    g = Matrix(1.0I, w, w)
    D, b = zeros(w^2, w^2), zeros(w, w)
    for (s, a) in enumerate(A)
        D .+= kron(g, a' * a) + kron(a * a', g) - kron(a, a) - kron(a', a')
        b .+= m[s] * (a * a' - a' * a)
    end
    D .+= vec(g) * vec(g)'
    gen = reshape(Symmetric(D) \ vec(b), w, w)
    e = eigen(Symmetric((gen + gen') / 2))
    q = round.(Int, e.values)
    println("virtual charges: largest distance from an integer ", maximum(abs, e.values - q))
    rotated = [e.vectors' * a * e.vectors for a in A]
    kept = [rotated[s] .* ((q .- q') .== m[s]) for s in eachindex(A)]
    println("discarded weight ", sqrt(sum(norm(x - y)^2 for (x, y) in zip(rotated, kept))))
    return kept, q
end

function fixed_points(A, count, rescale = normalize)
    w = size(A[1], 1)
    L = R = Matrix(1.0I, w, w)
    for _ in 1:count
        R = rescale(transfer(A, R))
        L = rescale(transfer(transpose.(A), L))
    end
    return L, R
end

# The stored tensor is in the symmetric gauge with sorted Schmidt values, so the leading w
# virtual states are the truncation to bond dimension w.
function background(id, w, m)
    T = read_trial(id)
    A, q = charge_basis([T[1:w, s, 1:w] for s in axes(T, 2)], m)
    V = E = sum(kron(a, a) for a in A)
    for _ in 1:8
        V = V * V
    end
    return A / sqrt(tr(E * V) / tr(V)), q
end

function energy_matrix(A, h)
    p = [a * b for a in A for b in A]
    return sum(kron(p[s], sum(h[s, t] * p[t] for t in eachindex(p))) for s in eachindex(p))
end

# One real insertion optimized at the momentum π + angle, with the far environment replaced by
# the fixed points of the infinite transfer matrix (for the search only).
function insertion(A, q, m, bond, angle)
    w, d = length(q), length(A)
    E = sum(kron(a, a) for a in A)
    L, R = fixed_points(A, 400)
    v, u = vec(L), vec(R)
    v /= dot(v, u)
    L = reshape(v, w, w)
    e = dot(v, energy_matrix(A, bond) * u)
    println("background energy per rung ", e)
    h = bond - e * I
    K = energy_matrix(A, h)
    D = inv(I - E + u * v')
    ML = reshape(D' * (K' * v), w, w)
    MR = reshape(D * (K * u), w, w)
    h4(s, t, i, j) = h[d*(s-1)+t, d*(i-1)+j]

    # One coordinate per allowed matrix element of the charged tensor.
    ix = [(i, s, j) for i in 1:w, s in 1:d, j in 1:w if q[i] - q[j] == m[s] - 1]
    n = length(ix)
    N, C, F = [zeros(n, n) for _ in 1:3]
    LA, AR = [L * a for a in A], [a * R for a in A]
    X, Y, P, Z, T, G = [zeros(n, w^2) for _ in 1:6]
    for s in 1:d, t in 1:d
        # N and C are the overlap and the energy at separation zero; F is the bond that joins
        # two adjacent insertions.
        M = sum(h4(a, s, b, t) * (A[a]' * L * A[b]) for a in 1:d, b in 1:d)
        W = sum(h4(s, a, t, b) * (A[a] * R * A[b]') for a in 1:d, b in 1:d)
        for (c, (i, b, j)) in enumerate(ix), (f, (k, g, l)) in enumerate(ix)
            b == s && g == t || continue
            if s == t
                N[c, f] = L[i, k] * R[j, l]
                C[c, f] = ML[i, k] * R[j, l] + L[i, k] * MR[j, l]
            end
            C[c, f] += M[i, k] * R[j, l] + L[i, k] * W[j, l]
            F[c, f] = sum(h4(s, a, b2, t) * LA[b2][i, k] * AR[a][j, l] for a in 1:d, b2 in 1:d)
        end
    end
    aa = [L * A[a] * A[b] for a in 1:d, b in 1:d]
    bb = [A[a] * A[b] * R for a in 1:d, b in 1:d]
    triples = collect(Iterators.product(1:d, 1:d, 1:d))
    for s in 1:d
        p = ML * A[s] + sum(h4(a, s, b, c) * A[a]' * L * A[b] * A[c] for (a, b, c) in triples)
        z = A[s] * MR + sum(h4(a, b, s, c) * A[a] * A[b] * R * A[c]' for (a, b, c) in triples)
        for (c, (i, b, j)) in enumerate(ix)
            b == s || continue
            for k in 1:w, l in 1:w
                f = (k - 1) * w + l
                X[c, f] = (j == k) * LA[s][i, l]
                Y[c, f] = (l == i) * AR[s][k, j]
                P[c, f] = (j == k) * p[i, l]
                Z[c, f] = (l == i) * z[k, j]
                T[c, f] = sum(h4(s, a, t, g) * A[a][j, k] * aa[t, g][i, l]
                    for (a, t, g) in triples)
                G[c, f] = sum(h4(t, g, a, s) * A[a][l, i] * bb[t, g][k, j]
                    for (a, t, g) in triples)
            end
        end
    end
    # Sum all positive separations by the resolvent and add the transpose.
    z = -cis(angle)
    S = inv(I - z * E)
    V = real.(z * X * S * Y')
    J = real.(z * (F + (P + z * T) * S * Y' + X * S * (Z' + z * G') + z^2 * X * S * K * S * Y'))
    # The gauge directions have zero norm: solve on the range of the overlap matrix.
    overlap = eigen(Symmetric(N + V + V'))
    keep = overlap.values .> 1e-9 * maximum(overlap.values)
    U = overlap.vectors[:, keep] ./ sqrt.(overlap.values[keep])'
    low = eigen(Symmetric(U' * (C + J + J') * U))
    println("$(count(keep)) of $n directions kept; lowest excitation energies ",
        low.values[1:min(4, end)])
    x = U * low.vectors[:, 1]
    B = [zeros(w, w) for _ in 1:d]
    for ((i, s, j), r) in zip(ix, x)
        B[s][i, j] = r
    end
    return B
end

function main(id, w, angle, path)
    ispath(path) && error("choose a new path")
    c = couplings(POINTS[id].coupling)
    m = c.cell.charge
    A, q = background(id, w, m)
    B = insertion(A, q, m, c.h, angle)
    B ./= maximum(abs, reduce(vcat, vec.(B)))
    encode(T) = string.(round.(BigInt, vec(permutedims(cat(T...; dims = 3), (1, 3, 2))) .*
                                       2.0^30))
    write_result(path, Dict("format" => "background A and insertion B, entries x 2^-30, " *
            "(left, rung, right) column-major, with the virtual charges",
        "source_point" => id, "A" => encode(A), "B" => encode(B), "charge" => string.(q));
        compact = true)
end

main(ARGS[1], parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4])
