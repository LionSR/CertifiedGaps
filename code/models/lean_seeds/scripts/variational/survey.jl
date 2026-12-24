# NON-CERTIFYING survey (Float64) of the one-sided seed route of METHOD.md, section 6.
#
# The two seed purities are bounded below using
#   * upper bounds on the partition function of the small ring only, Z_n(β) and Z_n(2β);
#   * variational lower bounds on the large ring from its k lowest states,
#     Z_2n(b) ≥ Σ_{i ≤ k} exp(-b E_i) at b = β and b = 2β,
# through  P_s(n, β) = Z_2n(β)/Z_n(β)²  and
#          P_τ(2n, β) = Z_2n(2β)/Z_2n(β)² ≥ Z_2n(2β)/Z_n(β)⁴   (from P_s(n, β) ≤ 1).
# For every parameter point with a named seed in `lean/CertifiedGaps/Models`, the script finds for
# each k the seed temperature β ∈ ℕ/8 with the best gap bound. Run from the repository root:
#   julia --project=code/julia code/models/lean_seeds/scripts/variational/survey.jl
using CertifiedGaps, JSON3, KrylovKit, LinearAlgebra, Printf, Random, SparseArrays

const OUT = joinpath(@__DIR__, "..", "..", "results", "variational")
const KS = (1, 2, 4, 8, 16)

"Spin-S matrices (Sx, iSy, Sz); iSy is real."
function spin(S)
    m = S:-1:-S
    up = diagm(1 => [sqrt(S * (S + 1) - m[i] * m[i + 1]) for i in 1:(length(m) - 1)])
    return (up + up') / 2, (up - up') / 2, diagm(collect(float.(m)))
end

exchange(S) = ((x, y, z) = spin(S); kron(x, x) - kron(y, y) + kron(z, z))

"Add the matrix `A` on the given (ordered) `sites` of `n` spins of dimension `q` to a triplet list."
function add_term!(I_, J_, V_, n, q, sites::NTuple{N,Int}, A::Matrix{Float64}) where {N}
    strides = q .^ (sites .- 1)                       # site 1 is the least significant digit
    offset = [sum((r ÷ q^(N - p)) % q * strides[p] for p in 1:N) for r in 0:(q^N - 1)]
    for s in 0:(q^n - 1)
        c = 0
        for w in strides
            c = q * c + (s ÷ w) % q
        end
        for r in 0:(q^N - 1)
            iszero(A[r + 1, c + 1]) && continue
            push!(I_, 1 + s - offset[c + 1] + offset[r + 1])
            push!(J_, s + 1)
            push!(V_, A[r + 1, c + 1])
        end
    end
end

"Σ_t A_t on `n` spins of dimension `q`, as a sparse matrix; `terms` lists pairs (sites, A)."
function assemble(n, q, terms)
    I_, J_, V_ = Int[], Int[], Float64[]
    for (sites, A) in terms
        add_term!(I_, J_, V_, n, q, sites, Matrix{Float64}(A))
    end
    return sparse(I_, J_, V_, q^n, q^n)
end

ringbonds(L) = [(j, mod1(j + 1, L)) for j in 1:L]
const X = [0.0 1; 1 0]
const Z = [1.0 0; 0 -1]

ising(g, h) = L -> assemble(L, 2, vcat([((j,), -g * X - h * Z) for j in 1:L],
    [(b, -kron(Z, Z)) for b in ringbonds(L)]))
staggered(h) = L -> assemble(L, 2, vcat([((j,), -h * (-1)^j * Z / 2) for j in 1:L],
    [(b, exchange(1 // 2)) for b in ringbonds(L)]))
dimerized(S, δ) = L -> assemble(2L, Int(2S + 1),
    [((j, mod1(j + 1, 2L)), (isodd(j) ? 1 + δ : 1 - δ) * exchange(S)) for j in 1:(2L)])
legs(L) = vcat([(2a - 1, 2b - 1) for (a, b) in ringbonds(L)], [(2a, 2b) for (a, b) in ringbonds(L)])
rungs(L) = [(2j - 1, 2j) for j in 1:L]
ladder(J) = L -> assemble(2L, 2, vcat([(b, exchange(1 // 2)) for b in legs(L)],
    [(b, J * exchange(1 // 2)) for b in rungs(L)]))
isingladder(g) = L -> assemble(2L, 2, vcat([(b, -kron(Z, Z)) for b in vcat(legs(L), rungs(L))],
    [((j,), -g * X) for j in 1:(2L)]))
largeD(D) = L -> assemble(L, 3, vcat([((j,), D * spin(1)[3]^2) for j in 1:L],
    [(b, exchange(1)) for b in ringbonds(L)]))

"The points of the seven `seeds` statements: name, Hamiltonian, n₀, β₀ and the stated defects."
function targets()
    T = Any[]
    root = joinpath(@__DIR__, "..", "..", "results", "ising", "inventory.json")
    for r in JSON3.read(read(root, String)).rows
        name = r.model
        frac(s) = (p = parse.(Int, split(s, r"/+|_")); length(p) == 1 ? p[1] / 1 : p[1] / p[2])
        H = if startswith(name, "Ising g")
            m = match(r"g(\S+) h(\S+)", name)
            ising(frac(m[1]), frac(m[2]))
        elseif startswith(name, "Staggered")
            staggered(frac(name[(findfirst('h', name) + 1):end]))
        elseif startswith(name, "Dimerized half")
            dimerized(1 // 2, frac(split(name, " d")[2]))
        elseif startswith(name, "Dimerized one")
            dimerized(1 // 1, 0.9)
        elseif startswith(name, "Heisenberg ladder")
            ladder(4.0)
        elseif startswith(name, "Ising ladder")
            isingladder(3.0)
        else
            largeD(frac(split(name, " ")[2]))
        end
        push!(T, (; name, H, n = r.n0, β = r.beta, s = r.eps_s, t = r.eps_t))
    end
    # The cheapest points without a one-sided seed at the stated n₀, on longer rings.
    for (name, n) in [("Ising g1//1 h1//20", 8), ("Ising g3//2 h1//20", 8),
        ("Ising g3//2 h1//10", 8), ("Staggered h1_4", 10)]
        p = only(filter(p -> p.name == name, T))
        push!(T, (; p..., n))
    end
    return T
end

logz(E, β) = (m = minimum(E); -β * m + log(sum(e -> exp(-β * (e - m)), E)))

"Best (β, εₛ, εₜ, gap bound) over the grid for the k lowest states of the large ring."
function best(small, large, k, βs)
    top = nothing
    for β in βs
        z, low = logz(small, β), large[1:k]
        s = -expm1(logz(low, β) - 2z)
        t = -expm1(logz(low, 2β) - 4z)
        (s < 0.45 && t < 0.2) || continue
        b = certified_gap_bound(max(s, 0.0), max(t, 0.0), β)
        b.bound !== nothing && (top === nothing || b.bound > top.gap) &&
            (top = (; k, beta = β, eps_s = s, eps_t = t, gap = b.bound))
    end
    return top
end

function main()
    Random.seed!(1)
    rows = Any[]
    for p in sort(targets(); by = p -> startswith(p.name, "Large"))   # largest rings last
        small = eigvals(Symmetric(Matrix(p.H(p.n))))
        A = p.H(2p.n)
        large = if size(A, 1) ≤ 4096
            eigvals(Symmetric(Matrix(A)))
        else
            # Block start: a single Krylov vector could miss copies of a degenerate level, which
            # would only weaken the lower bound.
            x = Block([randn(size(A, 1)) for _ in 1:4])
            sort(eigsolve(A, x, 16, :SR; ishermitian = true, krylovdim = 80, tol = 1e-7)[1])
        end
        gap0 = certified_gap_bound(p.s, p.t, p.β).bound
        found = filter(!isnothing, [best(small, large, k, 1:0.125:30) for k in KS])
        push!(rows, (; p.name, p.n, dim_small = length(small), dim_large = size(A, 1),
            stated = (; beta = p.β, eps_s = p.s, eps_t = p.t, gap = gap0), one_sided = found))
        @printf("%-20s n=%d D=%4d→%7d stated β=%5.2f gap %.4f |", p.name, p.n,
            length(small), size(A, 1), p.β, gap0)
        for f in found
            @printf(" k%d: β=%.3f (%.3g, %.3g) %.4f |", f.k, f.beta, f.eps_s, f.eps_t, f.gap)
        end
        println()
        flush(stdout)
    end
    mkpath(OUT)
    open(joinpath(OUT, "survey.json"), "w") do io
        JSON3.pretty(io, (; status = "NON-CERTIFYING Float64 planning survey", rows))
    end
end

main()
