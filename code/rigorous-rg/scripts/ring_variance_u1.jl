# Floating-point diagnostic (not a certificate): energy and energy variance of a
# translation-invariant ring matrix-product state ψ(s₁…s_N) = Tr(A_{s₁} ⋯ A_{s_N}) of the spin-1
# Heisenberg ring H = Σ_j S_j·S_{j+1}, for real matrices A_s with a U(1) (S^z) block structure:
# every virtual index i carries a charge 2q_i (odd integer) and A_s[i, j] ≠ 0 only if
# 2q_j = 2q_i + 2s.
#
# Same formulas as trial_variance.jl (overlapping bond pairs included),
#   ⟨H'²⟩ = N [ Tr(E_{h'²} T^{N-2}) + 2 Tr(E_{h'h'} T^{N-3}) + Σ_{a+b=N-4} Tr(E_h' T^a E_h' T^b) ],
# but (i) the double-layer space is split into sectors of the charge difference c = q_i − q_i',
# which T and every insertion of an S^z-conserving operator preserve, so bond dimension D ~ 100
# needs matrices of size ~D²/8 instead of D²; (ii) the bond term is shifted, h' = h − e₀, so that
# ⟨H'⟩ ≈ 0 and the variance is not a difference of large numbers; (iii) the sum over a + b is
# computed by the doubling rule S_{m+n+1} = T^{m+1} S_n + S_m T^{n+1}, S_m = Σ_{a+b=m} T^a E T^b.
#
# Usage:
#   julia --project=code/julia code/rigorous-rg/scripts/ring_variance_u1.jl --validate 64
#       (the bond-dimension-26 integer trial state; expect E = −89.6948572839, var 4.964121e-4)
#   julia --project=code/julia code/rigorous-rg/scripts/ring_variance_u1.jl FILE.json N [N ...]
#       (a state written by vumps_spin1.jl; add --half to use the c ↔ −c symmetry)
using LinearAlgebra, Printf, JSON3

const SZ = [-1.0 0 0; 0 0 0; 0 0 1]                 # basis s = −1, 0, 1 (index s + 2)
const SP = [0 0 0; sqrt(2) 0 0; 0 sqrt(2) 0.0]      # S⁺[s+1, s] = √2
const SM = Matrix(SP')
const ID3 = Matrix(1.0I, 3, 3)

"Charge change m of a single-site operator O (S^z out − S^z in), or `nothing` if O = 0."
function op_charge(O)
    ms = unique(s - t for s in 1:3, t in 1:3 if O[s, t] != 0)
    isempty(ms) && return nothing
    length(ms) == 1 || error("operator without definite charge")
    ms[1]
end

"Sectors of the double-layer space: c => (I, I') with (2q[I] − 2q[I'])/2 = c."
function sectors(q2)
    D = length(q2)
    sec = Dict{Int,Tuple{Vector{Int},Vector{Int}}}()
    for i in 1:D, ip in 1:D
        c = div(q2[i] - q2[ip], 2)
        I, Ip = get!(sec, c, (Int[], Int[]))
        push!(I, i); push!(Ip, ip)
    end
    sec
end

"Block (sector c) → (sector c + m) of E[O] = Σ O[s, s'] A_s ⊗ A_{s'}; `nothing` if empty."
function site_block(A, sec, O, c)
    m = op_charge(O)
    (m === nothing || !haskey(sec, c) || !haskey(sec, c + m)) && return nothing
    I, Ip = sec[c]
    J, Jp = sec[c+m]
    M = zeros(length(I), length(J))
    for s in 1:3, t in 1:3
        O[s, t] == 0 && continue
        M .+= O[s, t] .* (A[s][I, J] .* A[t][Ip, Jp])
    end
    M
end

mulz(X, Y) = (X === nothing || Y === nothing) ? nothing : X * Y

"(T^{m+1}, S_m) with S_m = Σ_{a+b=m} T^a E T^b."
function power_sum(T, E, m)
    m == 0 && return (copy(T), copy(E))
    if isodd(m)
        P, S = power_sum(T, E, (m - 1) ÷ 2)
        return (P * P, P * S + S * P)
    end
    P, S = power_sum(T, E, m - 1)
    (T * P, T * S + E * P)
end

"""
    ring_moments(A, q2, N; e0)

Return `(E, variance)` of the ring state of `N ≥ 6` sites. `A` is a vector of three real D×D
matrices (s = −1, 0, 1), `q2` the charges 2q_i. `e0` is the energy shift per bond (any value is
exact in exact arithmetic; a value close to the energy per site minimizes cancellation).
`half = true` evaluates only the sectors c ≥ 0 and doubles c > 0; this is exact for the norm,
⟨H⟩ and the non-overlapping terms (layer exchange), and for the overlapping term it assumes
⟨h₁₂h₂₃⟩ = ⟨h₂₃h₁₂⟩ sector by sector, which holds for a reflection-symmetric state (compare
with `half = false` when in doubt; the command line `--half` flag selects it).
"""
function ring_moments(A, q2, N; e0=-1.4014840, half=false)
    sec = sectors(q2)
    # h' = Σ_k w_k O_k ⊗ O'_k
    terms = [(1.0, SZ, SZ), (0.5, SP, SM), (0.5, SM, SP), (-e0, ID3, ID3)]
    nrm = 0.0; m1 = 0.0; m2 = 0.0
    # Normalize T by its leading eigenvalue (sector c = 0) to avoid over/underflow.
    lam = maximum(abs, eigvals(site_block(A, sec, ID3, 0)))
    An = [a ./ sqrt(lam) for a in A]
    for c in sort(collect(keys(sec)))
        half && c < 0 && continue
        wc = (half && c > 0) ? 2.0 : 1.0
        n = length(sec[c][1])
        T = site_block(An, sec, ID3, c)
        Eh = zeros(n, n); Eh2 = zeros(n, n); Ehh = zeros(n, n)
        for (w, O, Op) in terms
            mO = op_charge(O)
            X = mulz(site_block(An, sec, O, c), site_block(An, sec, Op, c + mO))
            X === nothing || (Eh .+= w .* X)
            for (v, P, Pp) in terms
                # h'² on one bond: (O_k O_l) ⊗ (O'_k O'_l)
                OP = O * P
                mOP = op_charge(OP)
                if mOP !== nothing
                    Y = mulz(site_block(An, sec, OP, c), site_block(An, sec, Op * Pp, c + mOP))
                    Y === nothing || (Eh2 .+= (w * v) .* Y)
                end
                # h'_{12} h'_{23}: O_k ⊗ (O'_k O_l) ⊗ O'_l
                mid = Op * P
                mmid = op_charge(mid)
                if mmid !== nothing
                    Z = mulz(mulz(site_block(An, sec, O, c), site_block(An, sec, mid, c + mO)),
                        site_block(An, sec, Pp, c + mO + mmid))
                    Z === nothing || (Ehh .+= (w * v) .* Z)
                end
            end
        end
        P, S = power_sum(T, Eh, N - 4)          # P = T^{N-3}
        P2 = P * T                               # T^{N-2}
        nrm += wc * dot(transpose(P2), T * T)         # Tr T^N
        m1 += wc * dot(transpose(Eh), P2)
        m2 += wc * (dot(transpose(Eh2), P2) + 2 * dot(transpose(Ehh), P) + dot(transpose(Eh), S))
    end
    mean = N * m1 / nrm                          # ⟨H − N e0⟩
    (N * e0 + mean, N * m2 / nrm - mean^2)
end

"The bond-dimension-26 integer trial state of trial_variance.jl, with its charges 2q = d."
function trial_state_26()
    multiplets = [(l, a) for (l, k) in ((1, 4), (3, 3), (5, 1)) for a in 0:(k-1)]
    labels = [(l, a, d) for (l, a) in multiplets for d in (-l):2:l]
    diagonal = Dict(zip(multiplets, [-289, -84, -9, 33, -22, 27, 71, -11]))
    pairs = [(x, y) for x in multiplets for y in multiplets if y[1] - x[1] == 2]
    off = Dict(zip(pairs, [-11, -35, -28, -23, 16, -49, -6, -25, -20, -34, 9, -32, 1, 2, -16]))
    lookup = Dict(label => i for (i, label) in enumerate(labels))
    A = [zeros(length(labels), length(labels)) for _ in 1:3]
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
            A[s+2][i, lookup[(k, b, d + 2s)]] = p * factors[s+2]
        end
    end
    A, [d for (_, _, d) in labels]
end

"Read a state written by vumps_spin1.jl: returns (A, q2, metadata object)."
function read_state(path)
    obj = JSON3.read(read(path, String))
    D = Int(obj.D)
    A = [zeros(D, D) for _ in 1:3]
    for (k, key) in enumerate(("-1", "0", "1"))
        for e in obj.A[key]
            A[k][Int(e[1]), Int(e[2])] = Float64(e[3])
        end
    end
    A, Int.(collect(obj.charges_2q)), obj
end

function report(A, q2, Ns; half=false)
    for N in Ns
        t = @elapsed e, v = ring_moments(A, q2, N; half)
        @printf("N = %4d: E = %.10f, E/N = %.10f, variance = %.6e, variance/N = %.3e  (%.0f s)\n",
            N, e, e / N, v, v / N, t)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(2)
    args = filter(!=("--half"), ARGS)
    half = "--half" in ARGS
    if args[1] == "--validate"
        A, q2 = trial_state_26()
        report(A, q2, parse.(Int, args[2:end]); half)
    else
        A, q2, _ = read_state(args[1])
        report(A, q2, parse.(Int, args[2:end]); half)
    end
end
