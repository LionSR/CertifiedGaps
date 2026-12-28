# Review 04, floating-point diagnostic (not a certificate): Lanczos ground states of short spin-1
# Heisenberg rings in the sector of total S^z = 0, and the biquadratic bond expectation
# ⟨Σ_j (S_j·S_{j+1})²⟩/N in them, for comparison with the bound 2.3716 claimed for even N ≥ 128
# and with the value ≈ 2.37057 of the bond-dimension-100 state. Also checks, at each N, the
# inequality behind the bound: ⟨B⟩ ≤ (E₀(H) − E₀(H − λB))/λ with λ = 1/20000.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/review04_ed.jl N [N ...]
using SparseArrays, LinearAlgebra, KrylovKit, Printf

function exchange_matrix()                 # X = SWAP − 3 P_singlet, basis index 3a + b
    X = zeros(Int, 9, 9)
    for a in 0:2, b in 0:2
        X[3b+a+1, 3a+b+1] += 1
    end
    v = zeros(Int, 9)
    v[7] = 1; v[5] = -1; v[3] = 1
    X .- v * v'
end

function ring_operator(O, N, states, index)
    Is, Js, Vs = Int32[], Int32[], Float64[]
    for (col, c) in enumerate(states), j in 1:N
        k = j == N ? 1 : j + 1
        pj, pk = 3^(N - j), 3^(N - k)
        a, b = (c ÷ pj) % 3, (c ÷ pk) % 3
        base = c - a * pj - b * pk
        for ap in 0:2
            bp = a + b - ap
            0 <= bp <= 2 || continue
            o = O[3ap+bp+1, 3a+b+1]
            o == 0 && continue
            push!(Is, index[base+ap*pj+bp*pk]); push!(Js, col); push!(Vs, o)
        end
    end
    sparse(Is, Js, Vs, length(states), length(states))
end

function main(Ns)
    X = exchange_matrix()
    for N in Ns
        states = [c for c in 0:3^N-1 if sum(digits(c; base=3, pad=N)) == N]
        index = Dict(c => Int32(i) for (i, c) in enumerate(states))
        H = ring_operator(X, N, states, index)
        B = ring_operator(X * X, N, states, index)
        x0 = normalize!(randn(length(states)))
        vals, vecs, _ = eigsolve(H, x0, 2, :SR; ishermitian=true, tol=1e-12, krylovdim=40,
            maxiter=500)
        ψ = vecs[1]
        b = dot(ψ, B * ψ) / N
        lam = 1 / 20000
        vl, _, _ = eigsolve(H - lam * B, ψ, 1, :SR; ishermitian=true, tol=1e-13, krylovdim=40,
            maxiter=500)
        @printf("N = %2d: dim %8d, E0/N = %.10f, gap in S^z=0 = %.6f, <B>/N = %.8f, ", N,
            length(states), vals[1] / N, vals[2] - vals[1], b)
        @printf("<X>^2 = %.6f, (E0(H) - E0(H - B/20000))*20000/N = %.8f\n", (vals[1] / N)^2,
            (vals[1] - vl[1]) / lam / N)
        flush(stdout)
    end
end

main(parse.(Int, ARGS))
