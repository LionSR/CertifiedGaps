"""
    TwistedRings

Rigorous spectra of a translation-invariant ring of n cells whose closing bond is twisted by the
rotation g = R_z(θ), θ ∈ {0, π, 2π/3}. Here the cell is one strong bond of the dimerized spin-1/2
chain (`dimer_cell`), but the module only uses a `Cell`: d basis states with integer charges
S^z, and a real symmetric two-cell term h that conserves the total charge and is invariant under
the spin flip. On-site terms are part of h (half on each side).

Product states are coded by base-d digits (digit x at cell j has place value d^j).

*Uniform gauge.* The diagonal unitary W = exp(−iφ Σ_j j S^z_j), φ = θ/n, moves the seam twist into
every bond: a bond term that changes S^z_j by c and S^z_{j+1} by −c gets the phase e^{iφc}. The
result H(φ) commutes with the translation T (cell j → j + 1) and with M = Σ S^z_j. A block is
(M, m): total S^z = M and T = e^{2πim/n}, in the basis
|r, m⟩ = N_r^{-1/2} Σ_l e^{−2πiml/n} T^l |r⟩ over orbit representatives r.

*Equal blocks.* Spin flip maps (M, φ) → (−M, −φ); complex conjugation maps (m, φ) → (−m, −φ).
Hence (M, m) and (−M, −m) have equal spectra, at φ = 0 also (M, m) and (M, −m). At θ = π,
W with φ₀ = 2π/n maps H(−π/n) to H(π/n) and W T W† = e^{−iφ₀M} T, so (M, m) and (M, M − m) have
equal spectra. `block_list` builds one block of each class with its multiplicity.

*Rounding.* Every block is complex Hermitian with a `Float64` center; `matrix_error` bounds the
spectral norm of its distance to the true block (`Couplings`). Arithmetic model: IEEE binary64,
round to nearest, as in `CertifiedGaps.VerifiedSpectra`.
"""
module TwistedRings

using LinearAlgebra, SparseArrays, IntervalArithmetic, KrylovKit, Random
using CertifiedGaps.ExactArithmetic: RationalBig
using CertifiedGaps.VerifiedSpectra: verified_eigen, _gamma, _fnorm, _sqrt_up, _sqrt_down, TINY

export Cell, Couplings, RingTable, Levels, TWISTS, block_list, block, full_levels,
    partial_levels, dimer_cell, exchange

"The twist angles θ/π of the table columns 1, 2, 3 (g = 1, P, C)."
const TWISTS = (0 // 1, 1 // 1, 2 // 3)

"""
    Cell(charge, flip, bond)

A unit cell with d = length(charge) basis states: their integer charges S^z, the permutation
`flip` of the basis that reverses every charge (the spin flip), and the exact two-cell term
`bond` (d² × d², first cell slow, real symmetric), which must conserve the total charge and
commute with the flip of both cells. The constructor checks these properties exactly.
"""
struct Cell
    charge::Vector{Int}
    flip::Vector{Int}
    bond::Matrix{RationalBig}
    function Cell(charge, flip, bond)
        d = length(charge)
        size(bond) == (d^2, d^2) && bond == transpose(bond) || error("bond must be symmetric")
        sort(flip) == 1:d && all(x -> charge[flip[x]] == -charge[x], 1:d) ||
            error("the flip must be a permutation that reverses the charges")
        pair(x, y) = d * (x - 1) + y
        for x in 1:d, y in 1:d, x2 in 1:d, y2 in 1:d
            v = bond[pair(x2, y2), pair(x, y)]
            v == 0 || charge[x] + charge[y] == charge[x2] + charge[y2] ||
                error("the bond does not conserve the charge")
            v == bond[pair(flip[x2], flip[y2]), pair(flip[x], flip[y])] ||
                error("the bond is not invariant under the spin flip")
        end
        return new(collect(Int, charge), collect(Int, flip), bond)
    end
end
Base.size(c::Cell) = length(c.charge)

"S·S of two spins 1/2 in the basis ↑↑, ↑↓, ↓↑, ↓↓ (first spin slow), exact."
exchange() = RationalBig[1//4 0 0 0; 0 -1//4 1//2 0; 0 1//2 -1//4 0; 0 0 0 1//4]

"""
    dimer_cell(δ) -> Cell

One strong bond of the dimerized spin-1/2 chain in the physical S^z basis. State 2a + b + 1 has
the left spin a and the right spin b (0 = ↑, 1 = ↓), so the charges are 1, 0, 0, −1. The
two-cell term is the weak bond (1 − δ) S·S between the right spin of the first cell and the left
spin of the second, plus half of the strong bond (1 + δ) S·S of either cell:
Σ_j bond_{j,j+1} = H_L on every ring.
"""
function dimer_cell(δ)
    S, δ = exchange(), RationalBig(δ)
    bond = zeros(RationalBig, 16, 16)
    spins = Iterators.product(0:1, 0:1, 0:1, 0:1)
    # Cells x = (a, b) and y = (p, q) go to (u, v) and (r, s); pair index 4x + y + 1, x = 2a + b.
    index(a, b, p, q) = 4 * (2 * a + b) + 2 * p + q + 1
    two(i, j) = 2 * i + j + 1
    for (a, b, p, q) in spins, (u, v, r, s) in spins
        x = RationalBig(0)
        a == u && q == s && (x += (1 - δ) * S[two(v, r), two(b, p)])           # weak bond
        p == r && q == s && (x += (1 + δ) * S[two(u, v), two(a, b)] / 2)       # first cell
        a == u && b == v && (x += (1 + δ) * S[two(r, s), two(p, q)] / 2)       # second cell
        bond[index(u, v, r, s), index(a, b, p, q)] = x
    end
    return Cell([1, 0, 0, -1], [4, 3, 2, 1], bond)
end

"""
    Couplings(cell)

Float64 center `h` of the two-cell term, an exact bound `bond_error` on the Frobenius norm of
its distance to the true term, `absnorm` ≥ ‖ |h| ‖_F, and `moves` = the largest number of
nonzero entries in a column of h.
"""
struct Couplings
    cell::Cell
    h::Matrix{Float64}
    bond_error::RationalBig
    absnorm::RationalBig
    moves::Int
end
function Couplings(cell::Cell)
    h = Float64.(cell.bond)
    all(isfinite, h) || error("non-finite coupling")
    err2 = sum((RationalBig(x) - y)^2 for (x, y) in zip(h, cell.bond))
    issymmetric(h) || error("the bond center is not symmetric")
    moves = maximum(count(!iszero, c) for c in eachcol(h))
    return Couplings(cell, h, _sqrt_up(err2), _fnorm(h), moves)
end

"""
    matrix_error(c::Couplings, n)

Bound on ‖A − M‖₂ for every block: the couplings contribute n `bond_error`. Each stored entry is
a sum of at most n·`moves` terms v·e^{iφc}·e^{2πiml/n}·√(o_r/o_s) with float v; with phases
within 2⁻⁵² of the unit circle values the computed sum is within γ_K Σ|v|√(o_r/o_s) of the exact
one, K = n·`moves` + 74 (fewer than 60 further roundings per term). The matrix of the sums
Σ|v|√(o_r/o_s) is a principal submatrix of the m = 0 block of Σ_j |h|_{j,j+1}, so its norm is at
most n‖|h|‖_F.
"""
matrix_error(c::Couplings, n) = n * c.bond_error + _gamma(n * c.moves + 74) * n * c.absnorm

"Float64 center of e^{iπq}, checked by interval arithmetic to lie within 2⁻⁵² of the true value."
function phase(q::Rational)
    q = mod(q, 2)
    x = interval(BigFloat, RationalBig(q))
    re, im = cospi(x), sinpi(x)
    z = complex(Float64(mid(re)), Float64(mid(im)))
    d = interval(mag(re - interval(BigFloat, real(z))))^2 +
        interval(mag(im - interval(BigFloat, imag(z))))^2
    sup(d) <= big(2.0)^-104 || error("phase e^{iπ $q} not enclosed")
    return z
end

"Orbit data of the d^n product states: representative, shift with c = T^shift rep, period, S^z."
struct RingTable
    n::Int
    d::Int
    rep::Vector{Int32}
    shift::Vector{Int8}
    period::Vector{Int8}
    sz::Vector{Int8}
end
function RingTable(n::Integer, cell::Cell)
    d = size(cell)
    n >= 2 && big(d)^n < 2^30 || throw(ArgumentError("ring length $n out of range"))
    N, top = d^n, d^(n - 1)
    rep, shift = fill(Int32(-1), N), zeros(Int8, N)
    period, sz = zeros(Int8, N), zeros(Int8, N)
    orbit = Int[]
    for c in 0:(N-1)                       # c is the smallest code of a new orbit
        rep[c+1] >= 0 && continue
        M, x = 0, c
        for _ in 1:n
            M += cell.charge[x%d+1]
            x ÷= d
        end
        empty!(orbit)
        x = c
        while true
            push!(orbit, x)
            x = (x % top) * d + x ÷ top    # T: the digit of cell j moves to cell j + 1
            x == c && break
        end
        for (l, y) in enumerate(orbit)
            rep[y+1], shift[y+1] = c, l - 1
            period[y+1], sz[y+1] = length(orbit), M
        end
    end
    return RingTable(n, d, rep, shift, period, sz)
end

"Blocks (M, m, multiplicity) with M ≤ `Mmax` of the twist column g, one per class of equal spectra."
function block_list(n, g; Mmax = n)
    out = Tuple{Int,Int,Int}[]
    for M in 0:Mmax, m in 0:(n-1)
        partner = g == 1 ? mod(-m, n) : g == 2 ? mod(M - m, n) : M == 0 ? mod(-m, n) : m
        partner < m && continue
        push!(out, (M, m, (M == 0 ? 1 : 2) * (partner == m ? 1 : 2)))
    end
    return out
end

"The sparse Float64 center of the block (M, m) of the ring with twist column g."
function block(t::RingTable, c::Couplings, g, M, m)
    n, d = t.n, t.d
    charge = c.cell.charge
    reps = Int32[]
    index = zeros(Int32, length(t.rep))
    for code in 0:(length(t.rep)-1)
        t.rep[code+1] == code && t.sz[code+1] == M && m * t.period[code+1] % n == 0 || continue
        push!(reps, code)
        index[code+1] = length(reps)
    end
    place = [d^j for j in 0:(n-1)]
    span = maximum(charge) - minimum(charge)
    hop = Dict(k => phase(TWISTS[g] * k // n) for k in -span:span)
    momentum = [phase(2 * mod(m * l, n) // n) for l in 0:(n-1)]
    # Nonzero transitions (x, y) → (x₂, y₂) of one bond, by input pair. The term raises the
    # charge of the first cell by charge[x₂] − charge[x].
    moves = [Tuple{Int,Int,ComplexF64}[] for _ in 1:d^2]
    for x in 0:(d-1), y in 0:(d-1), x2 in 0:(d-1), y2 in 0:(d-1)
        v = c.h[d*x2+y2+1, d*x+y+1]
        v == 0 || push!(moves[d*x+y+1], (x2 - x, y2 - y, v * hop[charge[x2+1]-charge[x+1]]))
    end
    # Columns are built one after another, summing repeated rows in the dense vector `column`.
    N = length(reps)
    colptr, rowval, nzval = Vector{Int32}(undef, N + 1), Int32[], ComplexF64[]
    column, touched = zeros(ComplexF64, N), Int32[]
    colptr[1] = 1
    sizehint!(rowval, 2n * N)
    sizehint!(nzval, 2n * N)
    for (j, r) in enumerate(reps)
        empty!(touched)
        for b in 1:n
            b2 = b == n ? 1 : b + 1
            x, y = (r ÷ place[b]) % d, (r ÷ place[b2]) % d
            for (dx, dy, v) in moves[d*x+y+1]
                s = r + dx * place[b] + dy * place[b2]
                i = index[t.rep[s+1]+1]
                i == 0 && continue
                ratio = sqrt(Float64(t.period[r+1]) / Float64(t.period[s+1]))
                i in touched || push!(touched, i)
                column[i] += v * momentum[t.shift[s+1]+1] * ratio
            end
        end
        for i in sort!(touched)
            push!(rowval, i)
            push!(nzval, column[i])
            column[i] = 0
        end
        colptr[j+1] = length(rowval) + 1
    end
    return SparseMatrixCSC{ComplexF64,Int32}(N, N, colptr, rowval, nzval)
end

"""
    Levels(center, radius, multiplicity, M, m, complete)

`multiplicity` copies of a block for which length(center) distinct eigenvalue indices have
eigenvalues within `radius` of the listed centers; `complete` if these are all eigenvalues.
"""
struct Levels
    center::Vector{Float64}
    radius::RationalBig
    multiplicity::Int
    M::Int
    m::Int
    complete::Bool
end

"Every block of the ring, enclosed completely by the core `verified_eigen`."
function full_levels(n, c::Couplings, g)
    t, ε = RingTable(n, c.cell), matrix_error(c, n)
    out = Levels[]
    for (M, m, mult) in block_list(n, g)
        A = Matrix(block(t, c, g, M, m))
        isempty(A) && continue
        for j in axes(A, 2)                # mirror the upper triangle: exactly Hermitian center
            A[j, j] = real(A[j, j])
            for i in (j+1):size(A, 1)
                A[i, j] = conj(A[j, i])
            end
        end
        e = verified_eigen(A; matrix_error = ε)
        push!(out, Levels(e.values, e.radius, mult, M, m, true))
    end
    sum(l.multiplicity * length(l.center) for l in out) == big(size(c.cell))^n ||
        error("the blocks of the ring of $n sites do not add up to d^$n states")
    return out
end

"Rows per chunk of the Gram matrix in `enclose_levels`."
const CHUNK = 2048

"""
    enclose_levels(A, V, Λ, ε, ρ) -> RationalBig

A radius r such that size(V, 2) distinct eigenvalue indices of every Hermitian matrix B with
‖B − A‖₂ ≤ ε have eigenvalues within r of the entries of Λ, in some order. V (N × k) and Λ are
arbitrary floats; ρ ≥ ‖|A|‖₂.

With η ≥ ‖V†V − I‖₂ < 1 the polar factor U of V has ‖V − U‖₂ ≤ p = η/(1 + √(1 − η)). So
S = BU − UΛ has ‖S‖₂ ≤ σ = ε + ‖AV − VΛ‖_F + (ρ + max|Λ|) p. Put K = U†BU and
E = BU − UK = (I − UU†)S. Then B − EU† − UE† leaves the range of U invariant and acts there as
K; the perturbation has norm ‖E‖₂ ≤ σ because U†E = 0. By Weyl, k distinct eigenvalue indices
of B lie within σ of the eigenvalues of K, and ‖K − Λ‖₂ = ‖U†S‖₂ ≤ σ. Hence r = 2σ.
"""
function enclose_levels(A::SparseMatrixCSC, V::Matrix{ComplexF64}, Λ::Vector{Float64},
    ε, ρ)
    N, k = size(V)
    all(isfinite, V) && all(isfinite, Λ) || error("non-finite Ritz data")
    p = maximum(diff(A.colptr))            # entries per column = per row (Hermitian pattern)
    R = A * V - V .* transpose(Λ)
    Vr, Vi = real(V), imag(V)
    # Gram matrix as a sum over chunks of rows: no term passes through more than
    # K = 2 CHUNK + (number of chunks) + 8 roundings, instead of 2N + 8.
    chunks = collect(Iterators.partition(1:N, CHUNK))
    Gr, Gi = -Matrix{Float64}(I, k, k), zeros(k, k)
    for rows in chunks
        x, y = Vr[rows, :], Vi[rows, :]
        Gr .+= transpose(x) * x .+ transpose(y) * y
        Gi .+= transpose(x) * y .- transpose(y) * x
    end
    K = 2CHUNK + length(chunks) + 8
    nV = _sqrt_up(_fnorm(Vr)^2 + _fnorm(Vi)^2)
    λ = RationalBig(maximum(abs, Λ))
    # Every real or imaginary part of R sums at most 2p + 2 products; √2 < 3/2 joins the parts.
    residual = _sqrt_up(_fnorm(real(R))^2 + _fnorm(imag(R))^2) +
               3 // 2 * _gamma(2p + 8) * (ρ + λ) * nV + N * k * (2p + 8) * TINY
    η = _sqrt_up(_fnorm(Gr)^2 + _fnorm(Gi)^2) + 2 * _gamma(K) * (nV^2 + k) +
        k^2 * (2N + 8) * TINY
    η < 1 // 4 || error("Ritz vectors far from orthonormal")
    polar = η / (1 + _sqrt_down(1 - η))
    return 2 * (RationalBig(ε) + residual + (ρ + λ) * polar)
end

"""
    partial_levels(n, c, g; howmany, Mmax, progress = false)

Verified enclosures of `howmany(M)` low levels of every block with M ≤ `Mmax`. The Lanczos
vectors are untrusted input of `enclose_levels`; missed levels are harmless, because the trace
bounds of `TraceTable` charge everything that is not listed to the tail.
"""
function partial_levels(n, c::Couplings, g; howmany, Mmax, progress = false)
    t, ε = RingTable(n, c.cell), matrix_error(c, n)
    ρ = n * c.absnorm * (1 + _gamma(n * c.moves + 74))
    blocks = block_list(n, g; Mmax)
    out = Vector{Levels}(undef, length(blocks))
    Threads.@threads :greedy for b in eachindex(blocks)
        (M, m, mult) = blocks[b]
        seconds = @elapsed begin
            A = block(t, c, g, M, m)
            N = size(A, 1)
            k = min(howmany(M), N ÷ 4)
            x0 = randn(MersenneTwister(1000M + m), ComplexF64, N)
            # A is Hermitian up to rounding; its adjoint acts column by column, which is faster.
            vals, vecs, _ = eigsolve(x -> A' * x, x0, k, :SR; ishermitian = true,
                krylovdim = 3k + 20, tol = 1e-8, maxiter = 60, verbosity = 0)
            k = min(k, length(vecs))
            V, Λ = reduce(hcat, vecs[1:k]), Float64.(real.(vals[1:k]))
            r = enclose_levels(A, V, Λ, ε, ρ)
        end
        out[b] = Levels(Λ, r, mult, M, m, false)
        progress && println("n=$n g=$g M=$M m=$m dim=$N levels=$k low=$(Λ[1]) high=$(Λ[end]) ",
            "radius=$(Float64(r)) $(round(seconds; digits = 1))s")
        flush(stdout)
    end
    return out
end

end
