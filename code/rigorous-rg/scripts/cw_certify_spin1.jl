# Certified lower bound on the whole spectrum of the spin-1 Heisenberg ring H_n = Σ_j S_j·S_{j+1}
# by the Collatz–Wielandt inequality, in exact integer arithmetic.
#
# After the sublattice rotation (S^± → -S^± on odd sites; n even) the Hamiltonian
#   H' = Σ_j [ S^z_j S^z_{j+1} - (S^+_j S^-_{j+1} + S^-_j S^+_{j+1})/2 ]
# is unitarily equivalent to H_n, is a real symmetric integer matrix in the S^z basis, and has
# nonpositive off-diagonal entries. For an entrywise positive integer vector V with
#   b (H' V)_i ≥ a V_i   for every basis state i,
# every eigenvalue of H_n is at least a/b (Lean: `CertifiedGroundStates.CollatzWielandt.le_quadratic`).
#
# Floating point is used only to *find* V (Lanczos and power iterations in each S^z_tot sector;
# sectors m and -m are related by the spin flip, so only m ≥ 0 is computed). The inequality is
# then checked for every basis state of every sector in `Int128` arithmetic with no rounding:
# V_i ≤ 2^96, |(H' V)_i| ≤ 3n·2^96, |a| < 2^26, b = 10^6, so every product is below 2^127.
#
# Usage: julia -t 4 --project=code/julia code/rigorous-rg/scripts/cw_certify_spin1.jl n a
#   certifies  H_n ≥ a / 10^6  (a is a negative integer), e.g.  16 -22446808
using LinearAlgebra, KrylovKit, Printf

const B = Int128(10)^6

"Basis of the sector S^z_tot = mtot: site values 0,1,2 ↔ m = -1,0,1, packed base 3, sorted."
function sector_basis(n, mtot)
    states = UInt64[]
    function rec(pos, code, m)
        abs(mtot - m) > n - pos && return
        if pos == n
            push!(states, code)
            return
        end
        for s in 0:2
            rec(pos + 1, code * 3 + UInt64(s), m + s - 1)
        end
    end
    rec(0, UInt64(0), 0)
    sort!(states)
end

"""y = H' x on one sector. Generic in the element type: `Float64` for the search, `Int128` for
the certificate (all matrix elements of H' are integers)."""
function apply_h!(y, x, states, n)
    pw = [UInt64(3)^k for k in 0:n-1]
    Threads.@threads for i in eachindex(states)
        c = states[i]
        acc = zero(eltype(x))
        diag = 0
        for j in 0:n-1
            k = (j + 1) % n
            sj = Int((c ÷ pw[j+1]) % 3)
            sk = Int((c ÷ pw[k+1]) % 3)
            diag += (sj - 1) * (sk - 1)
            if sj < 2 && sk > 0
                acc -= x[searchsortedfirst(states, c + pw[j+1] - pw[k+1])]
            end
            if sj > 0 && sk < 2
                acc -= x[searchsortedfirst(states, c - pw[j+1] + pw[k+1])]
            end
        end
        y[i] = diag * x[i] + acc
    end
    y
end

"Positive Float64 vector whose Collatz–Wielandt ratio is at least `target` (search only)."
function find_vector(states, n, target)
    dim = length(states)
    dim == 1 && return [1.0]
    op = x -> apply_h!(similar(x), x, states, n)
    _, vecs, _ = eigsolve(op, ones(dim) / sqrt(dim), 1, :SR; ishermitian=true,
        krylovdim=min(24, dim), tol=1e-9, maxiter=200)
    v = abs.(vecs[1])
    v .= max.(v, floatmin(Float64))
    w = similar(v)
    shift = 2.0 * n
    for it in 1:400
        apply_h!(w, v, states, n)
        lo = minimum(w ./ v)
        lo >= target && return v
        @. v = shift * v - w
        v ./= maximum(v)
    end
    error("power iteration did not reach the target ratio")
end

"Exact check of b (H' V)_i ≥ a V_i on one sector; returns the number of violations."
function exact_check(v, states, n, a::Int128)
    vmax = maximum(v)
    V = [max(Int128(1), Int128(round(ldexp(x / vmax, 96)))) for x in v]
    @assert all(x -> 0 < x <= Int128(2)^96, V)
    W = similar(V)
    apply_h!(W, V, states, n)
    count(i -> B * W[i] < a * V[i], eachindex(V))
end

function main()
    n = parse(Int, ARGS[1])
    a = parse(Int128, ARGS[2])
    @assert iseven(n) && 3n < 2^5 * 3 && abs(a) < Int128(2)^26
    claim = Float64(a) / 1e6
    total = 0
    for m in 0:n
        states = sector_basis(n, m)
        # The margin 2e-7 leaves room for the rounding of V to integers.
        v = find_vector(states, n, claim + 2e-7)
        bad = exact_check(v, states, n, a)
        total += (m == 0 ? 1 : 2) * length(states)
        @printf("sector |m| = %2d: dim %9d, violations %d\n", m, length(states), bad)
        bad == 0 || error("Collatz–Wielandt inequality fails in sector m = $m")
    end
    @assert total == big(3)^n
    @printf("CERTIFIED: every eigenvalue of the spin-1 Heisenberg ring of %d sites is ≥ %d/10^6\n",
        n, a)
end

main()
