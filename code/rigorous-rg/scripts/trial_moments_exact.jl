# Exact integer computation of ⟨ψ|ψ⟩, ⟨ψ|H|ψ⟩ and ⟨ψ|H²|ψ⟩ for the bond-dimension-26 integer
# matrix-product trial state ψ of the spin-1 Heisenberg ring H = Σ_j S_j·S_{j+1} on N sites
# (recipe of code/models/spin1/src/trials.jl).
#
# With T = Σ_s A_s ⊗ A_s and E_X the insertion of X on consecutive sites,
#   ⟨ψ|ψ⟩    = Tr T^N,
#   ⟨ψ|H|ψ⟩  = N Tr(E_h T^{N-2}),
#   ⟨ψ|H²|ψ⟩ = N [ Tr(E_{h²} T^{N-2}) + 2 Tr(E_{hh} T^{N-3}) + Tr(E_h K) ],
#   K = Σ_{a+b=N-4} T^a E_h T^b = upper-right block of [[T, E_h], [0, T]]^{N-3}.
# All matrices are integer and block diagonal in the charge difference of the two bond
# indices; every number printed is an exact integer (FLINT `ZZMatrix` arithmetic).
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/trial_moments_exact.jl OUT.json N [N ...]
using Nemo, JSON3, LinearAlgebra, Printf

function trial_matrices()
    multiplets = [(l, a) for (l, k) in ((1, 4), (3, 3), (5, 1)) for a in 0:(k-1)]
    labels = [(l, a, d) for (l, a) in multiplets for d in (-l):2:l]
    diagonal = Dict(zip(multiplets, [-289, -84, -9, 33, -22, 27, 71, -11]))
    pairs = [(x, y) for x in multiplets for y in multiplets if y[1] - x[1] == 2]
    off = Dict(zip(pairs, [-11, -35, -28, -23, 16, -49, -6, -25, -20, -34, 9, -32, 1, 2, -16]))
    lookup = Dict(label => i for (i, label) in enumerate(labels))
    A = Dict(s => zeros(BigInt, length(labels), length(labels)) for s in -1:1)
    for (i, (l, a, d)) in enumerate(labels), (k, b) in multiplets
        abs(k - l) <= 2 || continue
        p = k == l ? (a == b ? diagonal[(l, a)] : 0) :
            k > l ? off[((l, a), (k, b))] : -off[((k, b), (l, a))]
        r = div(d + l, 2)
        for s in -1:1
            abs(d + 2s) <= k || continue
            factors = k > l ?
                (2 * (l + 1 - r) * (l + 2 - r), 2 * (r + 1) * (l - r + 1), (r + 1) * (r + 2)) :
                k == l ? (2 * (l - r + 1), d, -(r + 1)) : (2, -2, 1)
            A[s][i, lookup[(k, b, d + 2s)]] = p * factors[s+2]
        end
    end
    labels, A
end

"Two-site bond S·S, integer entries, basis index 3(s+1)+(t+1)+1."
function bond_matrix()
    h = zeros(BigInt, 9, 9)
    idx(s, t) = 3 * (s + 1) + (t + 1) + 1
    for s in -1:1, t in -1:1
        h[idx(s, t), idx(s, t)] += s * t
        for δ in (-1, 1)
            abs(s + δ) <= 1 && abs(t - δ) <= 1 && (h[idx(s + δ, t - δ), idx(s, t)] += 1)
        end
    end
    h
end

"Insertion of a k-site operator X restricted to the bond pairs `prs` (one charge block)."
function insertion_block(A, X, k, prs)
    words = vec(collect(Iterators.product(ntuple(_ -> -1:1, k)...)))
    index(w) = foldl((acc, s) -> 3 * acc + (s + 1), w; init=0) + 1
    prods = Dict(w => reduce(*, (A[s] for s in w)) for w in words)
    m = length(prs)
    E = zeros(BigInt, m, m)
    for w in words, v in words
        x = X[index(w), index(v)]
        x == 0 && continue
        Pw, Pv = prods[w], prods[v]
        for (col, (c, d)) in enumerate(prs), (row, (a, b)) in enumerate(prs)
            pa = Pw[a, c]
            pa == 0 && continue
            E[row, col] += x * pa * Pv[b, d]
        end
    end
    E
end

zzmat(M) = matrix(ZZ, M)
trprod(X, Y) = tr(X * Y)

function main()
    out = ARGS[1]
    Ns = parse.(Int, ARGS[2:end])
    labels, A = trial_matrices()
    h = bond_matrix()
    I3 = Matrix{BigInt}(I, 3, 3)
    hh = kron(h, I3) * kron(I3, h)
    blocks = []
    for delta in -10:2:10
        prs = [(i, j) for i in eachindex(labels) for j in eachindex(labels)
               if labels[i][3] - labels[j][3] == delta]
        one = Matrix{BigInt}(I, 1, 1)
        T = insertion_block(A, Matrix{BigInt}(I, 3, 3), 1, prs)
        push!(blocks, (T=zzmat(T), Eh=zzmat(insertion_block(A, h, 2, prs)),
            Eh2=zzmat(insertion_block(A, h * h, 2, prs)),
            Ehh=zzmat(insertion_block(A, hh, 3, prs))))
    end
    @assert sum(nrows(b.T) for b in blocks) == 676
    results = Dict{String,Any}()
    for N in Ns
        t0 = time()
        nrm, eN, h2 = ZZ(0), ZZ(0), ZZ(0)
        for b in blocks
            m = nrows(b.T)
            M = vcat(hcat(b.T, b.Eh), hcat(zero_matrix(ZZ, m, m), b.T))
            P = M^(N - 3)
            Tk = P[1:m, 1:m]            # T^{N-3}
            K = P[1:m, (m+1):(2m)]      # Σ_{a+b=N-4} T^a E_h T^b
            Tk1 = Tk * b.T              # T^{N-2}
            nrm += trprod(Tk1, b.T * b.T)
            eN += trprod(b.Eh, Tk1)
            h2 += trprod(b.Eh2, Tk1) + 2 * trprod(b.Ehh, Tk) + trprod(b.Eh, K)
        end
        eN *= N
        h2 *= N
        e = Float64(BigFloat(BigInt(eN)) / BigFloat(BigInt(nrm)))
        var = Float64((BigFloat(BigInt(h2)) * BigFloat(BigInt(nrm)) - BigFloat(BigInt(eN))^2) /
                      BigFloat(BigInt(nrm))^2)
        @printf("N = %4d: E = %.12f, variance = %.9e  (%.1f s)\n", N, e, var, time() - t0)
        results[string(N)] = Dict("norm" => string(nrm), "energy_numerator" => string(eN),
            "h2_numerator" => string(h2), "energy_float" => e, "variance_float" => var)
    end
    open(out, "w") do io
        JSON3.pretty(io, Dict("state" => "spin-1 ring trial MPS, bond dimension 26",
            "definition" => "norm = <psi|psi>, energy_numerator = <psi|H|psi>, " *
                            "h2_numerator = <psi|H^2|psi>, exact integers",
            "lengths" => results))
    end
end

setprecision(BigFloat, 4096) do
    main()
end
