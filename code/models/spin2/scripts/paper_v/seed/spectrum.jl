# The seed needs a complete count even for partially solved blocks. See the assembly,
# polar-factor and complement arguments of Spin2Proof/seed/README.md. Julia uses the
# shared verified_eigen for complete blocks and binary64 checks below for partial ones.
# We avoid the archive's long-double assumption (false on Apple Silicon).

# A binary tree of height at most 13, one rounding for multiplication, and one optional
# diagonal subtraction. The order here matters; no reassociation or fast math.
function tree_dot(Q, j, k, lo, hi)
    lo == hi && return Q[lo, j] * Q[lo, k]
    mid = (lo + hi) ÷ 2
    return tree_dot(Q, j, k, lo, mid) + tree_dot(Q, j, k, mid + 1, hi)
end

function check_columns(H, D, Q)
    n, r = size(Q)
    @assert size(H) == (n, n) && 1 <= n <= 5000 && length(D) == r <= min(400, n)
    @assert issorted(D) && all(d -> abs(d) <= 90, D) && all(isfinite, Q)
    @assert all(<=(129), diff(H.colptr)) && issymmetric(H)

    # First bound every column's squared norm by 1.001 via the positive diagonal
    # sums. Cauchy-Schwarz then bounds each absolute product sum by 1.001. Including
    # the diagonal subtraction gives per-entry error γ₁₅ * 2.001 < 3.4e-15, hence
    # <1.4e-12 Frobenius error. Exact Gram error is therefore below 1.2e-11.
    gram = 0.0
    for j in 1:r, k in 1:j
        dot = tree_dot(Q, j, k, 1, n)
        j == k && (@assert dot < 1.0001)
        gram += (j == k ? 1 : 2) * (dot - (j == k))^2
    end
    @assert gram < 1e-22

    # Symmetry and the column sums bound the spectral norm of |H| by 300. Sparse
    # multiplication needs at most 129 terms per entry. The Frobenius error in
    # HQ-QD is ≤ γ₂₆₀ (300+90) sqrt(400*1.001) < 2.4e-10. The final positive norm
    # sums have relative error < 1e-9, including 2 million residual squares. In both
    # tests gradual underflow contributes < 1e-280. Exact residual is below 1.1e-9.
    @assert maximum(sum(abs, H; dims = 1)) < 299
    residual = H * Q - Q .* transpose(D)
    @assert sum(abs2, residual) < (8e-10)^2
    return nothing
end

function check_complement(H, D, Q)
    # Construct and independently check a Cholesky witness. The shifted matrix B
    # is also the first part of the checked residual. BLAS summation order may vary.
    B = Matrix(H)
    for i in axes(B, 1)
        B[i, i] -= 13
    end
    if !isempty(D)
        mul!(B, Q .* transpose(14 .- D), transpose(Q), 1.0, 1.0)
    end
    L = Matrix(cholesky(Symmetric(B, :L)).L)
    @assert istril(L) && maximum(sum(abs2, L; dims = 2)) < 199

    # True squared row norms of L are <200 and ‖Q‖²<1.00001. The absolute-product
    # sums for any entry are <500 by Cauchy-Schwarz (‖H‖<87, shift 13, ‖14-D‖≤104).
    # Fewer than 20000 rounding steps per path give error <2e-9. Thus the exact
    # operator residual is ≤5000(1e-6+2e-9)<0.006, as required by the complement
    # argument. No correctness assumption is made about the Cholesky algorithm.
    BLAS.syrk!('L', 'N', -1.0, L, 1.0, B)
    for j in axes(B, 2), i in j:size(B, 1)
        @assert abs(B[i, j]) < 1e-6
    end
    return nothing
end

function partial_levels(H)
    n = size(H, 1)
    if n > 600
        # Lanczos is only a way to propose columns. If a degeneracy leaves a
        # low mode unrepresented, Cholesky can fail. Retry with dense candidates
        # and apply the same checks to the entire new list.
        initial = randn(Xoshiro(1000 + n), n)
        ds, qs, info = eigsolve(
            H,
            initial,
            64,
            :SR;
            ishermitian = true,
            krylovdim = 140,
            tol = 1e-12,
            maxiter = 20,
            verbosity = 0,
        )
        if info.converged >= 64 && ds[64] >= 13.1
            r = count(<(13.05), ds)
            D = ds[1:r]
            Q = r == 0 ? zeros(n, 0) : stack(qs[1:r])
            check_columns(H, D, Q)
            try
                check_complement(H, D, Q)
                return D
            catch err
                err isa PosDefException || rethrow()
            end
        end
    end
    F = eigen!(Symmetric(Matrix(H)), -91.0, 13.05)
    check_columns(H, F.values, F.vectors)
    check_complement(H, F.values, F.vectors)
    return F.values
end

function certify(H)
    n = size(H, 1)
    n == 0 && return Int[]
    if n <= 160
        full = verified_eigen(Matrix(H); matrix_error = 1//10^10)
        @assert full.radius <= 11//10^9
        return round.(Int, 1e9 .* full.values)
    end
    # The eigensolver supplies candidates only. A deficient list or inaccurate
    # approximation fails either the column check or the complement check.
    D = partial_levels(H)

    # For exact H, the polar factor J of Q has ‖J-Q‖<1.2e-11, and
    # ‖HJ-JD‖<3.5e-9 including the 1e-10 assembly error. Replacing the leading
    # block by D and dropping the cross terms costs <7e-9. The complement starts
    # above 12.99; the 12.95 cutoff and 12e-9 radii safely account for rounding.
    return [round(Int, d * 1e9) for d in D if d <= 12.95]
end

function spectrum(o, a)
    size_total = 0
    levels = Tuple{Int,Int}[]
    for m in 0:(2*o.n)
        for k in 0:(o.n-1)
            H = assemble(o, m, k, a)
            size_total += size(H, 1) * (1 + (m > 0))
            append!(levels, ((m, d) for d in certify(H)))
        end
        if o.n == 8
            println("seed angle ", a, " verified through magnetization ", m)
            flush(stdout)
        end
    end
    @assert size_total == 5^o.n
    missing = size_total - sum(1 + (m > 0) for (m, _) in levels)
    @assert missing >= 0
    return levels, missing
end

# Seed8.py's fixed-point Taylor enclosure. The 1000-unit margin covers the degree
# 16 remainder and rounding the reduced argument and all terms on the 10^40 grid.
const GRID = big(10)^30
const WORK = big(10)^40
function exp_interval(num, den = 10^9)
    @assert den > 0 && num <= 512 * den
    num <= -72 * den && return big(0), big(1)
    x = fld(num * WORK, 16384 * den)
    t = y = WORK
    for j in 1:16
        t = fld(t * x, j * WORK)
        y += t
    end
    l, u = y - 1000, y + 1000
    @assert l > 0
    for _ in 1:14
        l = fld(l * l, WORK)
        u = cld(u * u, WORK)
    end
    return fld(l, WORK ÷ GRID), cld(u, WORK ÷ GRID)
end

function signed_trace(spec, insert)
    levels, missing = spec
    lo = hi = big(0)
    for (m, d) in levels
        mult = (1 + (m > 0)) * (insert && isodd(m) ? -1 : 1)
        low = first(exp_interval(-3 * (d + 12)))
        up = last(exp_interval(-3 * (d - 12)))
        lo += mult * (mult > 0 ? low : up)
        hi += mult * (mult > 0 ? up : low)
    end
    tail = missing * last(exp_interval(-3 * 1294, 100))
    return (lo - tail)//GRID, (hi + tail)//GRID
end

function linear(coeff, traces)
    @assert length(coeff) == length(traces)
    lo = hi = Exact(0)
    for (a, (l, u)) in zip(coeff, traces)
        lo += a * (a >= 0 ? l : u)
        hi += a * (a >= 0 ? u : l)
    end
    return lo, hi
end

"""Enclose the three projected power sums from the complete twisted spectra."""
function moments(n)
    o = basis(n)
    specs = [spectrum(o, a) for a in 0:2]
    abc = [signed_trace(s, false) for s in specs]
    cd = [signed_trace(s, true) for s in specs[1:2]]
    A = linear((1//12, 1//4, 2//3), abc)
    B = linear((1//12, 1//4, -1//3), abc)
    X = linear((1//8, -1//8), cd)
    return A, B, X
end

"""Check the direct sixteenth-moment estimate from the three length-eight enclosures."""
function direct(v)
    @assert length(v) == 3 && all(t -> 0 <= t[1] <= t[2], v)
    a, b, x = last.(v)
    bound = a^2 + 2b^2 + 6x^2
    @assert all(last.(v) .<= SEED_CAPS)
    @assert bound <= SEED_UPPER
    return bound
end

# Optional stronger estimate from seed/tight.py. Polynomial coefficients are integers
# on the 10^7 grid. The powers used in the translated polynomial must be exact.
const FILTERS = (
    (1057707, (-13026, -1376457, 2662539), (55022, -1856124, -8446890)),
    (835889, (-4609, -1412410, 640290), (33463, -1128616, -5879671)),
    (804896, (-24428, -1392818, 4430685), (19680, -1479729, -3572150)),
)

function polynomial_cap(sequence, filter)
    r, pos, neg = filter
    u = big(r)//10^6
    for (s, w) in ((1, pos), (-1, neg))
        q = BigInt[0, w..., 10^7]
        z = [sum(q[j+1] * s^j * binomial(j, i) * u^(j - i) for j in i:4) for i in 0:4]
        @assert minimum(z) >= 0
        t = [sum(q[j+1] * q[k-j+1] for j in 0:4 if 0 <= k - j <= 4) for k in 2:8]
        @assert first(z)^2 > last(linear(t, sequence))
    end
    a = u^8
    b = last(last(sequence))
    @assert a <= b <= 2a
    return a^2 + (b - a)^2
end

"""Optionally replay the three polynomial caps from lengths 2 through 8."""
function tighter()
    rows = [moments(j) for j in 2:8]
    direct(last(rows))
    caps = [polynomial_cap(getindex.(rows, i), FILTERS[i]) for i in 1:3]
    a, b, x = caps
    bound = a + 2b + 6x
    @assert bound <= 28097//10000
    println("Tighter F(16,3) upper, units of 10^-8: ", ceil(BigInt, 10^8*bound))
    return bound
end
