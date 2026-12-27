# Floating-point diagnostic (not a certificate): energy and energy variance of the
# bond-dimension-26 integer matrix-product trial state of the spin-1 Heisenberg ring
# (recipe of code/models/spin1/src/trials.jl, upstream trials/original_trial.py).
#
# For the translation-invariant ring state ψ(s₁…s_N) = Tr(A_{s₁} ⋯ A_{s_N}) with transfer matrix
# T = Σ_s A_s ⊗ A_s,
#   ⟨ψ|ψ⟩   = Tr T^N,
#   ⟨ψ|H|ψ⟩ = N Tr(E_h T^{N-2}),
#   ⟨ψ|H²|ψ⟩ = N [ Tr(E_{h²} T^{N-2}) + 2 Tr(E_{hh} T^{N-3}) + Σ_{r=2}^{N-2} Tr(E_h T^{r-2} E_h T^{N-r-2}) ],
# where E_X inserts the operator X on consecutive sites.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/trial_variance.jl N [N ...]
using LinearAlgebra, Printf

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
    A
end

"Two-site Heisenberg bond S·S in the basis (s, t), s, t ∈ {-1, 0, 1} (index 3(s+1)+(t+1)+1)."
function bond_matrix()
    h = zeros(9, 9)
    idx(s, t) = 3 * (s + 1) + (t + 1) + 1
    for s in -1:1, t in -1:1
        h[idx(s, t), idx(s, t)] += s * t
        # (S⁺S⁻ + S⁻S⁺)/2: every nonzero spin-1 matrix element equals 1.
        for δ in (-1, 1)
            abs(s + δ) <= 1 && abs(t - δ) <= 1 && (h[idx(s + δ, t - δ), idx(s, t)] += 1)
        end
    end
    h
end

"Insertion E_X = Σ X[out, in] (A_out word) ⊗ (A_in word) of a k-site operator X."
function insertion(A, X, k)
    D = size(A[0], 1)
    words = vec(collect(Iterators.product(ntuple(_ -> -1:1, k)...)))
    # Operator index convention: first site most significant, as in `bond_matrix`.
    index(w) = foldl((acc, s) -> 3 * acc + (s + 1), w; init=0) + 1
    prods = Dict(w => reduce(*, (A[s] for s in w)) for w in words)
    E = zeros(D * D, D * D)
    for w in words, v in words
        x = X[index(w), index(v)]
        x == 0 && continue
        E .+= x .* kron(prods[w], prods[v])
    end
    E
end

function main()
    Aint = trial_matrices()
    scale = 0.0
    A0 = Dict(s => Float64.(Aint[s]) for s in -1:1)
    T0 = sum(kron(A0[s], A0[s]) for s in -1:1)
    scale = sqrt(maximum(abs, eigvals(T0)))
    A = Dict(s => A0[s] ./ scale for s in -1:1)
    T = sum(kron(A[s], A[s]) for s in -1:1)
    h = bond_matrix()
    I3 = Matrix(1.0I, 3, 3)
    Eh = insertion(A, h, 2)
    Eh2 = insertion(A, h * h, 2)
    Ehh = insertion(A, kron(h, I3) * kron(I3, h), 3)
    for N in parse.(Int, ARGS)
        pows = Vector{Matrix{Float64}}(undef, N - 1)   # pows[k+1] = T^k, k = 0..N-2
        pows[1] = Matrix(1.0I, size(T)...)
        for k in 1:N-2
            pows[k+1] = pows[k] * T
        end
        nrm = tr(pows[N-1] * T * T)
        e = N * tr(Eh * pows[N-1]) / nrm
        s = tr(Eh2 * pows[N-1]) + 2 * tr(Ehh * pows[N-2])
        EhT = [Eh * pows[k+1] for k in 0:N-4]
        for r in 2:N-2
            s += sum(EhT[r-1] .* transpose(EhT[N-r-1]))
        end
        h2 = N * s / nrm
        @printf("N = %4d: E = %.10f, E/N = %.10f, variance = %.6e, variance/N = %.3e\n",
            N, e, e / N, h2 - e^2, (h2 - e^2) / N)
    end
end

main()
