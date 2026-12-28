# Rigorous enclosures (Arb ball arithmetic) of the normalized energy ⟨H⟩ and of the variance
# ⟨H²⟩ − ⟨H⟩² of a translation-invariant ring matrix-product state
#     ψ(s₁…s_N) = Tr(A_{s₁} ⋯ A_{s_N})
# of the spin-1 Heisenberg ring H = Σ_j S_j·S_{j+1} on N sites, for the tensors written by
# vumps_spin1.jl (sparse triplets of Float64 with U(1) charges of the virtual indices).
#
# WHAT IS ENCLOSED.  The state is the one defined by the stored numbers taken as exact
# rationals: every triplet value is the IEEE binary64 number x obtained from the JSON text by
# JSON3, and x is used as the dyadic rational it is (`Rational{BigInt}(x)`, exact). The state need
# not be an eigenstate, normalized, or SU(2) symmetric. The script checks, token by token,
# that x is the correctly rounded (round-to-nearest-even) binary64 value of the decimal token in
# the file, so the state is equivalently "the file, decimals rounded to binary64"; a SHA-256 of
# the binary64 bit patterns (`tensor_bits_sha256`) pins it independently of any parser.
#
# FORMULAS (those of trial_moments_exact.jl, with a shifted bond term h' = h − e₀, e₀ = p/2^r an
# exact dyadic rational; H' = H − N e₀). With E[X] = Σ_{w,v} X[w,v] A_w ⊗ A_v the double-layer
# insertion of a k-site operator X (A_w = A_{w₁}⋯A_{w_k}) and T = E[1],
#     ⟨ψ|ψ⟩     = Tr T^N                       = Tr(E[1⊗1⊗1] T^{N-3}),
#     ⟨ψ|H'|ψ⟩  = N Tr(E[h'] T^{N-2})          = N Tr(E[h'⊗1] T^{N-3}),
#     ⟨ψ|H'²|ψ⟩ = N [ Tr(E[h'²⊗1] T^{N-3}) + Tr(E[h'₁₂h'₂₃ + h'₂₃h'₁₂] T^{N-3})
#                     + Tr(E[h'] S_{N-4}) ],    S_m = Σ_{a+b=m} T^a E[h'] T^b   (N ≥ 6),
#     ⟨H⟩ = N e₀ + ⟨H'⟩,    variance = ⟨H'²⟩ − ⟨H'⟩²   (the variance is shift invariant).
# The pair G(m) = (T^m, S_{m-1}) obeys G(m+n) = (T^m T^n, T^m S_{n-1} + S_{m-1} T^n); this is the
# block-triangular power [[T, E_h],[0, T]]^{m+n} written out (3 products instead of 8). The six
# lengths share one ladder: G(2^k) by squaring, G(53) = G(1)⊕G(4)⊕G(16)⊕G(32), G(61) = G(53)⊕G(8),
# G(125) = G(61)⊕G(64), … (an addition chain found by `make_plan` for any list of lengths).
#
# CHARGE SECTORS.  The script verifies from the file that every stored entry A_s[i, j] obeys
# charges_2q[j] = charges_2q[i] + 2s (and that no index pair occurs twice); it stops otherwise.
# Then T and every E[X] with S^z-conserving X leave invariant the span of the pairs (i, i') with
# (2q_i − 2q_i')/2 = c, and each trace is the sum over c of the traces of the blocks. This is an
# exact statement about the stored entries. Exchanging the two layers maps sector c to −c and
# E[X] to E[Xᵀ] (entrywise products of numbers commute). All X used here are real symmetric
# (h', h'², and the symmetrized h'₁₂h'₂₃ + h'₂₃h'₁₂; this is why the overlapping term is
# symmetrized), so the sector −c blocks are permutation conjugates of the sector c blocks and
# only c ≥ 0 is computed, with weight 2 for c > 0. `--full` computes every sector instead.
#
# ARITHMETIC MODEL (everything below enters the bounds and is rigorous):
#   1. Float64 → `Rational{BigInt}` (exact) → integers Ã_s = 2^K A_s (exact, K from the file).
#   2. Word products Ã_w (k ≤ 3) and all blocks of E[X] in exact `BigInt` arithmetic, with integer
#      operators 2^r h', 2^{2r} h'² , … ; the powers of two are removed by exact exponent shifts.
#   3. Integer → Arb ball (`arb_set_round_fmpz`, radius accounts for rounding), then ball matrix
#      products (`arb_mat_mul`), ball dot products (`arb_dot`) for the traces, ball sums and the
#      final ball division: FLINT/Arb midpoint-radius arithmetic at `--prec` bits (default 128).
#      No floating-point number without an error bound enters.
#   4. Final balls → exact dyadic endpoints (`arb_get_interval_fmpz_2exp`) → decimals rounded
#      outward in `Rational{BigInt}`.
# The trusted base is FLINT/Arb (and GMP), Julia `BigInt`/`Rational{BigInt}`, and this script.
#
# PRECISION (default 128 bits; the precision affects only the radii, never the rigor).  The
# variance is ~1e-7 to 1e-5 while ⟨H²⟩ ~ 1e4–1e6; with the shift e₀ ≈ energy per site, ⟨H'⟩² is
# ≲ 1e-6, so the cancellation costs < 25 bits. The radii also grow through the ~15 chained
# matrix products (entrywise bounds, blocks up to 2004 × 2004). Measured at 128 bits (relative
# rounding unit 3e-39): the final radius of the variance ball is ≤ 3.5e-27 for D = 100 and
# ≤ 1.2e-28 for D = 64 at N = 1024 (smaller at shorter N), against a variance ≥ 8e-8, so the
# outward decimal rounding (1e-10 for the energy, 1e-14 for the variance), not the arithmetic,
# limits the reported bounds. 128 bits keep the midpoints in Arb's inline two-limb storage:
# D = 100 (largest block 2004) needs 6 GB and 25 minutes on 4 cores; 256 bits give radii
# ~1e-67 but about twice the memory and time. The radii are printed and stored.
#
# Usage (from the repository root; `-t 4` parallelizes the exact construction, and with
# NEMO_THREADED=1 in the environment also FLINT's matrix products):
#   NEMO_THREADED=1 julia -t 4 --project=code/julia code/rigorous-rg/scripts/umps_moments_arb.jl \
#         [--prec 128] [--full] [--out OUT.json] FILE.json N [N ...]
#   julia -t 4 --project=code/julia code/rigorous-rg/scripts/umps_moments_arb.jl --trial26 N [N ...]
#       validation: the bond-dimension-26 integer state (`trial_matrices()` of
#       trial_moments_exact.jl); the enclosures must contain the exact rationals of
#       results/spin1_trial_moments.json. Exits with an error if they do not.
using Nemo, JSON3, SHA, LinearAlgebra, Printf, Pkg

const Q = Rational{BigInt}

# ---------------------------------------------------------------------------------------------
# Input: exact tensors
# ---------------------------------------------------------------------------------------------

"Exact rational value of a JSON decimal token such as `-1.25e-3`."
function decimal_rational(tok::AbstractString)
    m = match(r"^(-?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$", tok)
    m === nothing && error("unrecognized number token: $tok")
    frac = m[3] === nothing ? "" : m[3]
    ex = (m[4] === nothing ? 0 : parse(Int, m[4])) - length(frac)
    v = parse(BigInt, m[2] * frac) * (ex >= 0 ? Q(big(10)^ex) : Q(1, big(10)^(-ex)))
    m[1] == "-" ? -v : v
end

"True iff the binary64 number `x` is the round-to-nearest-even value of the rational `r`."
function correctly_rounded(x::Float64, r::Q)
    isfinite(x) || return false
    xr = Q(x)
    xr == r && return true
    lo, hi = Q(prevfloat(x)), Q(nextfloat(x))
    dl, dh = (xr - lo) / 2, (hi - xr) / 2          # half-gaps (exact; no overflow in this range)
    d = r - xr
    (-dl < d < dh) && return true
    # ties go to the even significand
    (d == dh || d == -dl) && iseven(reinterpret(UInt64, x))
end

"""
    read_state_exact(path)

Read a state written by vumps_spin1.jl. Returns `(A, q2, info)`: `A[s+2]` is the D×D matrix of
exact rationals (s = −1, 0, 1), `q2` the charges 2q_i. Verifies the charge rule on every stored
entry, the absence of duplicate entries, and that the Float64 values are the correctly rounded
decimal tokens of the file.
"""
function read_state_exact(path)
    text = read(path, String)
    obj = JSON3.read(text)
    D = Int(obj.D)
    q2 = Int.(collect(obj.charges_2q))
    length(q2) == D || error("charges_2q has length $(length(q2)) ≠ D = $D")
    A = [zeros(Q, D, D) for _ in 1:3]
    seen = [falses(D, D) for _ in 1:3]
    bits = IOBuffer()
    floats = Float64[]
    nnz = 0
    for (k, key) in enumerate(("-1", "0", "1"))
        for e in obj.A[key]
            (isinteger(e[1]) && isinteger(e[2])) || error("non-integer index in A[$key]")
            i, j = Int(e[1]), Int(e[2])
            x = e[3]
            x isa Float64 || (x isa Integer ? (x = Float64(x)) : error("value is not a number"))
            isfinite(x) || error("non-finite entry")
            (1 <= i <= D && 1 <= j <= D) || error("index out of range in A[$key]")
            seen[k][i, j] && error("duplicate entry ($i, $j) in A[$key]")
            seen[k][i, j] = true
            q2[j] == q2[i] + 2 * (k - 2) ||
                error("charge rule violated by A[$key][$i, $j] = $x; the sector decomposition " *
                      "is not valid for this file")
            A[k][i, j] = Q(x)                      # exact: a binary64 number is a dyadic rational
            write(bits, Int32(k - 2), Int32(i), Int32(j), htol(reinterpret(UInt64, x)))
            push!(floats, x)
            nnz += 1
        end
    end
    # Token-level check of the decimal → binary64 conversion: the k-th triplet in the text of
    # A[key] must be the decimal whose correctly rounded binary64 value is the k-th parsed value.
    ntok = 0
    pos = Dict{String,Vector{Float64}}()
    for (k, key) in enumerate(("-1", "0", "1"))
        vals = Float64[]
        for e in obj.A[key]
            push!(vals, Float64(e[3]))
        end
        pos[key] = vals
    end
    for key in ("-1", "0", "1")
        # the array of triplets that follows  "key":[
        m = match(Regex("\"" * key * "\"\\s*:\\s*\\[((?:\\s*\\[[^\\[\\]]*\\]\\s*,?)*)\\]"), text)
        m === nothing && error("cannot locate A[$key] in the text of $path")
        num = raw"\s*([^,\[\]\s]+)\s*"
        toks = collect(eachmatch(Regex(raw"\[" * num * "," * num * "," * num * raw"\]"), m[1]))
        length(toks) == length(pos[key]) ||
            error("token count mismatch in A[$key]: $(length(toks)) vs $(length(pos[key]))")
        for (t, x) in zip(toks, pos[key])
            correctly_rounded(x, decimal_rational(t[3])) ||
                error("Float64 $x is not the correctly rounded value of the token $(t[3])")
            ntok += 1
        end
    end
    ntok == nnz || error("token count mismatch")
    info = (D=D, nnz=nnz, tensor_bits_sha256=bytes2hex(sha256(take!(bits))),
        file_sha256=bytes2hex(sha256(text)), decimal_tokens_verified=ntok)
    A, q2, info
end

"`trial_matrices()` evaluated from the source text of trial_moments_exact.jl (that file runs
its `main()` when included, so only this one function definition is parsed and evaluated)."
function trial26_state()
    src = read(joinpath(@__DIR__, "trial_moments_exact.jl"), String)
    at = findfirst("function trial_matrices()", src)
    ex, _ = Meta.parse(src, first(at))
    f = Core.eval(Module(:TrialDef), ex)
    labels, Adict = Base.invokelatest(f)
    A = [Q.(Adict[s]) for s in -1:1]
    q2 = [d for (_, _, d) in labels]
    D = length(q2)
    for k in 1:3, i in 1:D, j in 1:D
        (A[k][i, j] == 0 || q2[j] == q2[i] + 2 * (k - 2)) || error("charge rule violated")
    end
    A, q2
end

# ---------------------------------------------------------------------------------------------
# Exact integer construction of the sector blocks
# ---------------------------------------------------------------------------------------------

"Two-site bond S·S in the basis index 3(s+1)+(t+1)+1 (integer entries)."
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

words(k) = vec([reverse(t) for t in Iterators.product(ntuple(_ -> 1:3, k)...)])
word_index(w) = foldl((acc, s) -> 3 * acc + (s - 1), w; init=0) + 1

"Row-wise sparse form of an integer matrix: for every row the (column, value) list."
sparse_rows(M) = [[(j, M[i, j]) for j in axes(M, 2) if !iszero(M[i, j])] for i in axes(M, 1)]

"""
    insertion_terms(Aint, X, k)

Sector-independent data of E[X] = Σ_{w,v} X[w,v] Ã_w ⊗ Ã_v = Σ_v Q_v ⊗ Ã_v, Q_v = Σ_w X[w,v] Ã_w
(k-site X, integer matrix 3^k × 3^k): the list over words v of the row-sparse forms of
(Q_v, Ã_v). Exact integer arithmetic (FLINT `ZZMatrix` products).
"""
function insertion_terms(Aint, X, k)
    ws = words(k)
    all(word_index(w) == n for (n, w) in enumerate(ws)) || error("word order")
    Az = [matrix(ZZ, a) for a in Aint]
    prods = [BigInt.(Matrix(reduce(*, (Az[s] for s in w)))) for w in ws]
    D = size(Aint[1], 1)
    terms = Tuple{Vector{Vector{Tuple{Int,BigInt}}},Vector{Vector{Tuple{Int,BigInt}}}}[]
    for (vi, v) in enumerate(ws)
        Qv = zeros(BigInt, D, D)
        for wi in eachindex(ws)
            iszero(X[wi, vi]) || (Qv .+= X[wi, vi] .* prods[wi])
        end
        iszero(Qv) && continue
        push!(terms, (sparse_rows(Qv), sparse_rows(prods[vi])))
    end
    terms
end

"""
    insertion_block(terms, I, Ip, idx)

Exact integer block of E[X] (`terms = insertion_terms(Aint, X, k)`) on the sector with pair list
`(I[r], Ip[r])`; `idx[i, i']` is the position of a pair in the sector (0 if absent). Row (a, b),
column (c, d): Σ_{w,v} X[w,v] Ã_w[a,c] Ã_v[b,d], the convention of trial_moments_exact.jl.
Errors if X does not preserve the sector.
"""
function insertion_block(terms, I, Ip, idx)
    n = length(I)
    E = Matrix{BigInt}(undef, n, n)
    for t in eachindex(E)
        E[t] = BigInt(0)
    end
    bad = Threads.Atomic{Int}(0)
    Threads.@threads for r in 1:n
        a, b = I[r], Ip[r]
        tmp = BigInt(0)
        for (Qr, Pr) in terms
            qa, pb = Qr[a], Pr[b]
            (isempty(qa) || isempty(pb)) && continue
            for (c, qv) in qa, (d, pv) in pb
                col = idx[c, d]
                if col == 0
                    Threads.atomic_add!(bad, 1)
                    continue
                end
                Base.GMP.MPZ.mul!(tmp, qv, pv)
                Base.GMP.MPZ.add!(E[r, col], tmp)
            end
        end
    end
    bad[] == 0 || error("operator insertion does not preserve the charge sector")
    E
end

"Ball matrix of the integer matrix `E` times 2^`sh` (the shift is exact)."
function to_arb(RR, E::Matrix{BigInt}, sh::Int)
    n = size(E, 1)
    M = zero_matrix(RR, n, n)
    for j in 1:n, i in 1:n
        iszero(E[i, j]) || (M[i, j] = ldexp(RR(ZZ(E[i, j])), sh))
    end
    M
end

# ---------------------------------------------------------------------------------------------
# Ball linear algebra
# ---------------------------------------------------------------------------------------------

"Tr(X·Y) = Σ_i ⟨row i of X, row i of Yt⟩ with `Yt = transpose(Y)`, by `arb_dot` (rigorous)."
function trace_product(X::ArbMatrix, Yt::ArbMatrix)
    RR = base_ring(X)
    n = nrows(X)
    acc, z = RR(0), RR(0)
    p = precision(RR)
    for i in 1:n
        ccall((:arb_dot, Nemo.libflint), Nothing,
            (Ref{ArbFieldElem}, Ptr{Nothing}, Cint, Ptr{ArbFieldElem}, Int, Ptr{ArbFieldElem},
                Int, Int, Int),
            z, C_NULL, 0, Nemo.mat_entry_ptr(X, i, 1), 1, Nemo.mat_entry_ptr(Yt, i, 1), 1, n, p)
        acc += z
    end
    acc
end

"Run the finalizers of dropped ball matrices and return freed C memory to the system."
function release_memory()
    GC.gc()
    Sys.islinux() && ccall(:malloc_trim, Cint, (Csize_t,), 0)
    nothing
end

"Addition chain for the exponents `ms`: list of (out, a, b) with G(out) = G(a) ⊕ G(b), from G(1)."
function make_plan(ms)
    ops = Tuple{Int,Int,Int}[]
    have = Set([1])
    function power(k)                                  # ensure G(2^k)
        (1 << k) in have && return
        power(k - 1)
        push!(ops, (1 << k, 1 << (k - 1), 1 << (k - 1)))
        push!(have, 1 << k)
    end
    done = Int[]
    for m in sort(unique(ms))
        m in have && (push!(done, m); continue)
        cands = [t for t in done if t < m]
        base = isempty(cands) ? 0 : argmin(t -> count_ones(m - t), cands)
        (base == 0 || count_ones(m - base) > count_ones(m) - 1) && (base = 0)
        acc = base
        for k in 0:62
            ((m - base) >> k) & 1 == 1 || continue
            power(k)
            if acc == 0
                acc = 1 << k
            else
                push!(ops, (acc + (1 << k), acc, 1 << k))
                acc += 1 << k
                push!(have, acc)
            end
        end
        push!(done, m)
    end
    ops
end

"Exact dyadic endpoints (as rationals) of a ball."
function endpoints(x::ArbFieldElem)
    isfinite(x) || error("non-finite ball")
    a, b, e = ZZ(), ZZ(), ZZ()
    ccall((:arb_get_interval_fmpz_2exp, Nemo.libflint), Nothing,
        (Ref{ZZRingElem}, Ref{ZZRingElem}, Ref{ZZRingElem}, Ref{ArbFieldElem}), a, b, e, x)
    ee = Int(e)
    s = ee >= 0 ? Q(big(2)^ee) : Q(1, big(2)^(-ee))
    BigInt(a) * s, BigInt(b) * s
end

"""
    sector_moments(RR, Aint, K, q2, c, ms, hs; log)

Ball values of Tr(T³ P), Tr(E[h'⊗1] P), Tr(E[h'²⊗1 + h'₁₂h'₂₃ + h'₂₃h'₁₂] P) + Tr(E[h'] S) in the
charge sector `c`, for every exponent m in `ms` (P = T^m, S = S_{m-1}). The integer tensors
`Aint` = 2^K A are used, so a k-site insertion carries 2^{kK}; all blocks are scaled to the
tensors A exactly.
"""
function sector_moments(RR, Aint, K, q2, c, ms, hs; log=true)
    D = length(q2)
    I, Ip = Int[], Int[]
    idx = zeros(Int, D, D)
    for i in 1:D, ip in 1:D
        if q2[i] - q2[ip] == 2c
            push!(I, i); push!(Ip, ip)
            idx[i, ip] = length(I)
        end
    end
    n = length(I)
    r = hs.r
    t0 = time()
    blk(X, k, deg) = to_arb(RR, insertion_block(X, I, Ip, idx), -k * K - deg * r)
    T = blk(hs.one1, 1, 0)
    Eh = blk(hs.h, 2, 1)
    X0 = blk(hs.one3, 3, 0)          # T³
    X1 = blk(hs.h1, 3, 1)            # E[h'⊗1] = E[h'] T
    X2 = blk(hs.w, 3, 2)             # E[h'²⊗1 + h'₁₂h'₂₃ + h'₂₃h'₁₂]
    tbuild = time() - t0
    plan = make_plan(ms)
    lastuse = Dict{Int,Int}()
    for (t, (_, a, b)) in enumerate(plan)
        lastuse[a] = t; lastuse[b] = t
    end
    G = Dict{Int,Tuple{ArbMatrix,ArbMatrix}}(1 => (T, Eh))
    out = Dict{Int,NTuple{3,ArbFieldElem}}()
    function measure(m)
        P, S = G[m]
        Pt, St = transpose(P), transpose(S)
        out[m] = (trace_product(X0, Pt), trace_product(X1, Pt),
            trace_product(X2, Pt) + trace_product(Eh, St))
    end
    1 in ms && measure(1)
    nmul = 0
    for (t, (o, a, b)) in enumerate(plan)
        Pa, Sa = G[a]
        Pb, Sb = G[b]
        G[o] = (Pa * Pb, Pa * Sb + Sa * Pb)
        nmul += 3
        o in ms && measure(o)
        for x in (a, b)
            lastuse[x] == t && delete!(G, x)
        end
        Pa = Sa = Pb = Sb = nothing
        release_memory()
    end
    log && @printf("  sector c = %2d: n = %4d, build %.1f s, %d ball products, total %.1f s\n",
        c, n, tbuild, nmul, time() - t0)
    flush(stdout)
    out
end

"Integer operators of the shifted bond term h' = h − e₀, e₀ = p/2^r (scaled by 2^{r·degree})."
function shifted_operators(p::BigInt, r::Int)
    h = bond_matrix()
    one(k) = Matrix{BigInt}(I, 3^k, 3^k)
    hp = big(2)^r .* h .- p .* one(2)                  # 2^r h'
    h12, h23 = kron(hp, one(1)), kron(one(1), hp)
    w = kron(hp * hp, one(1)) .+ h12 * h23 .+ h23 * h12    # 2^{2r}(h'²⊗1 + h'₁₂h'₂₃ + h'₂₃h'₁₂)
    for X in (hp, h12, w)
        X == transpose(X) || error("operator not symmetric")
    end
    (r=r, e0=Q(p, big(2)^r), one1=one(1), one3=one(3), h=hp, h1=h12, w=w)
end

"The operators of `shifted_operators` replaced by their `insertion_terms`."
function operator_terms(Aint, hs)
    (r=hs.r, e0=hs.e0, one1=insertion_terms(Aint, hs.one1, 1),
        one3=insertion_terms(Aint, hs.one3, 3),
        h=insertion_terms(Aint, hs.h, 2), h1=insertion_terms(Aint, hs.h1, 3),
        w=insertion_terms(Aint, hs.w, 3))
end

"""
    ring_enclosures(A, q2, Ns; prec, e0, full)

Balls for the energy and the variance of the ring state for each length in `Ns`. Returns a
dictionary N => (energy, variance, norm) of `ArbFieldElem`.
"""
function ring_enclosures(A::Vector{Matrix{Q}}, q2, Ns; prec=128, e0=-1.4014840, full=false)
    all(>=(6), Ns) || error("the formulas need N ≥ 6")
    RR = ArbField(prec)
    K = maximum(x -> iszero(x) ? 0 : trailing_zeros(denominator(x)), Iterators.flatten(A))
    all(x -> ispow2(denominator(x)), Iterators.flatten(A)) || error("non-dyadic entry")
    Aint = [BigInt.(a .* big(2)^K) for a in A]
    r = 32
    hs = operator_terms(Aint, shifted_operators(BigInt(round(BigFloat(e0) * big(2)^r)), r))
    cs = sort(unique(div(a - b, 2) for a in q2, b in q2))
    all(iseven(a - b) for a in q2, b in q2) || error("charge differences must be even")
    ms = [N - 3 for N in Ns]
    tot = Dict(m => (RR(0), RR(0), RR(0)) for m in ms)
    for c in cs
        (!full && c < 0) && continue
        wgt = (!full && c > 0) ? 2 : 1
        res = sector_moments(RR, Aint, K, q2, c, ms, hs)
        for m in ms
            tot[m] = tot[m] .+ wgt .* res[m]
        end
    end
    out = Dict{Int,Any}()
    for N in Ns
        nrm, m1, m2 = tot[N-3]
        contains_zero(nrm) && error("norm ball contains zero at N = $N; raise --prec")
        mean = N * m1 / nrm                           # ⟨H − N e₀⟩
        energy = RR(ZZ(N) * numerator(hs.e0)) / RR(ZZ(denominator(hs.e0))) + mean
        variance = N * m2 / nrm - mean^2
        out[N] = (energy=energy, variance=variance, norm=nrm)
    end
    out
end

# ---------------------------------------------------------------------------------------------
# Decimal output
# ---------------------------------------------------------------------------------------------

dec_floor(x::Q, d) = fld(numerator(x) * big(10)^d, denominator(x))
dec_ceil(x::Q, d) = cld(numerator(x) * big(10)^d, denominator(x))
"Decimal string of the integer `n` divided by 10^d."
function dec_string(n::BigInt, d)
    s = string(abs(n))
    length(s) <= d && (s = "0"^(d - length(s) + 1) * s)
    (n < 0 ? "-" : "") * s[1:end-d] * "." * s[end-d+1:end]
end
arbstr(x) = string(x)

"Decimals needed to show `sig` significant digits of the positive rational `x` (at least `dmin`)."
function decimals_for(x::Q, sig, dmin)
    d = dmin
    while dec_ceil(x, d) < big(10)^(sig - 1)
        d += 1
    end
    d
end

"A Float64 upper bound of the nonnegative rational `x` (used only to report radii)."
radius_up(x::Q) = nextfloat(Float64(BigFloat(x)))

function summarize(N, r; edigits=10, vsig=6)
    elo, ehi = endpoints(r.energy)
    vlo, vhi = endpoints(r.variance)
    vd = decimals_for(max(vhi, Q(1, big(10)^60)), vsig, 14)
    e_lo = dec_string(dec_floor(elo, edigits), edigits)
    e_hi = dec_string(dec_ceil(ehi, edigits), edigits)
    V = dec_string(dec_ceil(vhi, vd), vd)
    V_lo = dec_string(dec_floor(vlo, vd), vd)
    (N=N, e_lo=e_lo, e_hi=e_hi, V=V, V_lower=V_lo, elo=elo, ehi=ehi, vlo=vlo, vhi=vhi,
        energy_radius=radius_up((ehi - elo) / 2), variance_radius=radius_up((vhi - vlo) / 2),
        energy_ball=arbstr(r.energy), variance_ball=arbstr(r.variance))
end

function versions()
    deps = Pkg.dependencies()
    nemo = first(v for (_, v) in deps if v.name == "Nemo")
    fl = first(v for (_, v) in deps if v.name == "FLINT_jll")
    (julia=string(VERSION), nemo=string(nemo.version), flint_jll=string(fl.version))
end

function main(args)
    prec, full, out, trial = 128, false, nothing, false
    rest = String[]
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--prec"
            prec = parse(Int, args[i+1]); i += 1
        elseif a == "--out"
            out = args[i+1]; i += 1
        elseif a == "--full"
            full = true
        elseif a == "--trial26"
            trial = true
        else
            push!(rest, a)
        end
        i += 1
    end
    # FLINT-internal threads need NEMO_THREADED=1 in the environment (Nemo requirement).
    get(ENV, "NEMO_THREADED", "") == "1" && Nemo.flint_set_num_threads(Threads.nthreads())
    if trial
        Ns = parse.(Int, rest)
        A, q2 = trial26_state()
        # e₀ = −1.40148 is also near the energy per site of this state; any dyadic e₀ is rigorous.
        t = @elapsed res = ring_enclosures(A, q2, Ns; prec, full)
        ref = joinpath(@__DIR__, "..", "results", "spin1_trial_moments.json")
        data = JSON3.read(read(ref, String))
        ok = true
        for N in Ns
            s = summarize(N, res[N])
            @printf("N = %4d: E ∈ [%s, %s], V ≤ %s (≥ %s), radii %.1e, %.1e\n", N, s.e_lo, s.e_hi,
                s.V, s.V_lower, s.energy_radius, s.variance_radius)
            if haskey(data.lengths, Symbol(N))
                d = data.lengths[Symbol(N)]
                nrm, eN = parse(BigInt, d.norm), parse(BigInt, d.energy_numerator)
                h2 = parse(BigInt, d.h2_numerator)
                E = eN // nrm
                var = h2 // nrm - E^2
                good = s.elo <= E <= s.ehi && s.vlo <= var <= s.vhi
                # the norm of the stored integer state itself (the evaluator uses the same tensors)
                nlo, nhi = endpoints(res[N].norm)
                good &= nlo <= nrm <= nhi
                ok &= good
                println("    exact rational energy, variance and norm inside the balls: ", good)
            else
                println("    (no exact reference for this length)")
            end
        end
        @printf("total %.1f s\n", t)
        ok || error("VALIDATION FAILED")
        return
    end
    path = rest[1]
    Ns = parse.(Int, rest[2:end])
    A, q2, info = read_state_exact(path)
    println("D = $(info.D), $(info.nnz) stored entries, charge rule verified on all of them, ",
        "$(info.decimal_tokens_verified) decimal tokens verified as correctly rounded binary64")
    t = @elapsed res = ring_enclosures(A, q2, Ns; prec, full)
    println("N | e_lo | e_hi | V (variance ≤) | variance ≥ | radius(E) | radius(var)")
    lengths = Dict{String,Any}()
    for N in Ns
        s = summarize(N, res[N])
        @printf("%d | %s | %s | %s | %s | %.1e | %.1e\n", N, s.e_lo, s.e_hi, s.V, s.V_lower,
            s.energy_radius, s.variance_radius)
        lengths[string(N)] = Dict("e_lo" => s.e_lo, "e_hi" => s.e_hi, "V" => s.V,
            "variance_lower" => s.V_lower, "energy_ball_radius" => s.energy_radius,
            "variance_ball_radius" => s.variance_radius, "energy_ball" => s.energy_ball,
            "variance_ball" => s.variance_ball)
    end
    @printf("total %.1f s\n", t)
    if out !== nothing
        v = versions()
        open(out, "w") do io
            JSON3.pretty(io, Dict(
                "description" => "Rigorous enclosures (Arb ball arithmetic) for the ring state " *
                    "psi(s_1..s_N) = Tr(A_{s_1}...A_{s_N}) defined by the stored binary64 tensor " *
                    "entries taken as exact rationals; H = sum_j S_j.S_{j+1}, spin 1, N sites. " *
                    "e_lo <= <H> <= e_hi and <H^2> - <H>^2 <= V for the normalized state " *
                    "(decimals rounded outward; variance_lower is a lower bound).",
                "tensor_file" => basename(path), "tensor_file_sha256" => info.file_sha256,
                "tensor_bits_sha256" => info.tensor_bits_sha256,
                "tensor_bits_definition" => "SHA-256 of the concatenation over stored entries, " *
                    "in file order for s = -1, 0, 1, of Int32(s), Int32(i), Int32(j) (native " *
                    "little endian) and the 8 little-endian bytes of the binary64 value",
                "script" => "code/rigorous-rg/scripts/umps_moments_arb.jl",
                "script_sha256" => bytes2hex(sha256(read(@__FILE__))),
                "D" => info.D, "stored_entries" => info.nnz,
                "charge_rule_verified" => true,
                "decimal_tokens_verified_correctly_rounded" => info.decimal_tokens_verified,
                "sectors" => full ? "all charge differences" : "c >= 0, weight 2 for c > 0",
                "arithmetic" => "exact BigInt construction; FLINT/Arb ball matrix products, " *
                    "dot products and division; exact dyadic endpoints; outward decimal rounding",
                "precision_bits" => prec,
                "energy_shift_per_bond" => "round(-1.4014840 * 2^32) / 2^32 (exact dyadic)",
                "julia_version" => v.julia, "nemo_version" => v.nemo,
                "flint_jll_version" => v.flint_jll,
                "threads" => Threads.nthreads(), "wall_time_seconds" => round(t; digits=1),
                "lengths" => lengths))
        end
        println("wrote ", out)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
