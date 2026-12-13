# The magnetization and momentum orbits follow Spin2Proof/seed/blocks.py. Word labels
# are base-five integers starting at zero. Only Julia array indices start at one.
function orbits(n)
    @assert 2 <= n <= 8
    rep, d, ix, mag, refl = ntuple(_ -> zeros(Int, 5^n), 5)
    reps = Int[]
    for w in 0:(5^n-1)
        t = w
        best = w
        for j in 0:(n-1)
            digit = t % 5
            mag[w+1] += digit - 2
            refl[w+1] += 5^mod(-j, n) * digit
            t = t ÷ 5 + digit * 5^(n - 1)
            if t < best
                ix[w+1] = j + 1
                best = t
            end
            t == w && d[w+1] == 0 && (d[w+1] = j + 1)
        end
        @assert t == w && d[w+1] > 0
        rep[w+1] = best
        w == best && push!(reps, w)
    end
    return (; n, rep, d, ix, mag, refl, reps)
end

# The rational Machin and fixed-point Taylor computations use exactly the grid
# sizes and directed rounding from the assembly proof of seed/README.md.
function cosine_table(n)
    grid = big(10)^22
    p = round(BigInt, machin(19) * grid)
    v = Float64[]
    for a in 0:30n
        x = round(BigInt, (p * a)//(60n))
        y = t = grid
        for j in 1:16
            t = -fld(t * x * x, grid^2 * (2j) * (2j - 1))
            y += t
        end
        push!(v, Float64(y//grid))
    end
    half = vcat(v, -v[(end-1):-1:1])
    return vcat(half, half[(end-1):-1:2])
end

function square_table()
    grid = big(10)^17
    return [Float64(isqrt((i * grid^2) ÷ j)//grid) for i in 1:288, j in 1:128]
end

"""Precompute the integer orbit and phase data for all three twists at length n."""
function basis(n)
    words = orbits(n)
    return (; words..., cosines = cosine_table(n), roots = square_table())
end

"""Construct a symmetric block centered at the rational energy shift 4.761248 n."""
function assemble(o, m, k, a)
    (; n, rep, d, ix, mag, refl, reps, cosines, roots) = o
    @assert 0 <= m <= 2n && 0 <= k < n && 0 <= a < 3
    per = 120n
    ss = filter(w -> mag[w+1] == m && k * d[w+1] % n == 0, reps)
    dim = length(ss)
    loc = Dict(w => i for (i, w) in enumerate(ss))

    # An antiunitary reflection makes it possible to use real symmetric blocks.
    reflected = refl[ss .+ 1]
    R = [loc[rep[t+1]] for t in reflected]
    q = [mod(-120 * k * ix[t+1], per) for t in reflected]
    @assert R[R] == 1:dim && q[R] == q
    den = ones(Int, dim)
    ind = zeros(Int, 2, dim)
    ph = zeros(Int, 2, dim)
    for i in eachindex(ss)
        ind[1, i] = min(i, R[i])
        if i == R[i]
            @assert iseven(q[i])
            ph[1, i] = q[i] ÷ 2
        else
            ind[2, i] = max(i, R[i])
            den[i] = 2
            ph[1, i] = i < R[i] ? 0 : q[i]
            ph[2, i] = ph[1, i] + (i < R[i] ? per ÷ 4 : -per ÷ 4)
        end
    end

    rows = Int[]
    cols = Int[]
    vals = Float64[]
    counts = zeros(Int, dim)
    diag = zeros(Int, dim)
    for j in 0:(n-1)
        p = 5^j
        h = 5^mod(j + 1, n)
        for (src, w) in enumerate(ss)
            x = w ÷ p % 5 - 2
            y = w ÷ h % 5 - 2
            diag[src] += x * y
            x < 2 && y > -2 || continue
            t = w + p - h
            k * d[t+1] % n == 0 || continue
            dst = loc[rep[t+1]]
            theta = (0, 60, 40)[a+1] - 120 * k * ix[t+1]
            nom = (6 - x * (x + 1)) * (6 - y * (y - 1)) * d[w+1]
            deno = d[t+1] * den[src] * den[dst]
            coeff = roots[nom, deno] * 0.5
            for u in 1:2, v in 1:2
                r = ind[u, dst]
                c = ind[v, src]
                r * c == 0 && continue
                phase = mod(theta + ph[v, src] - ph[u, dst], per)
                push!(rows, r)
                push!(cols, c)
                push!(vals, coeff * cosines[phase+1])
                counts[r] += 1
                counts[c] += 1
            end
        end
    end
    # The assembly error bound of 10^-10 uses this bound on additions per row.
    @assert all(<=(128), counts)
    M = sparse(rows, cols, vals, dim, dim)
    H = dropzeros!(M + transpose(M) + spdiagm(0 => diag .+ 4.761248 * n))
    @assert issymmetric(H) && all(<=(129), diff(H.colptr))
    return H
end
