# Resolve (I-K)⁻¹ through degree five. Each new radius also bounds the
# convolution of all earlier local rounding errors with this inverse.
function short_moments(K, n)
    N = size(K[0, 0].x, 1)
    B = Dict((0, 0)=>Ball(Matrix{Int64}(I, N, N), 0))
    sizes = Dict((0, 0)=>ONE)
    res = Dict{PairKey,BigInt}()
    err = Dict((0, 0)=>big(0))
    for r in 1:n
        for d in 0:(r<n-1 ? 5 : 0)
            pieces = Ball[]
            for ((l, j), k) in K
                src = (r-l-1, d-j)
                haskey(B, src) && push!(pieces, k*B[src])
            end
            isempty(pieces) && continue
            z = add(pieces)
            B[r, d] = center(z)
            res[r, d] = z.rad
            sizes[r, d] = z.nm
            err[r, d] = sum(
                cm(v, sizes[r-b, d-i]+err[r-b, d-i]) for
                ((b, i), v) in res if haskey(sizes, (r-b, d-i))
            )
        end
        for d in 0:5
            delete!(B, (r-8, d))
        end
    end
    Z = B[n, 0]
    ret = [(sum(big, diag(Z.x))*pow2(Z.e), uproot(N)*err[n, 0]//ONE)]
    for j in 1:6
        x = F(0)
        e = big(0)
        for ((l, a), k) in K
            key = (n-l-1, j-a)
            a>0 && haskey(B, key) || continue
            u, v = pairing(k, radius(B[key], err[key]))
            x+=a*u
            e+=a*v
        end
        fac = n*factorial(j-1)
        push!(ret, (fac*x, fac*e//ONE))
    end
    ret
end


function convolution(a, b)
    v = zeros(F, length(a)+length(b)-1)
    for i in eachindex(a), j in eachindex(b)
        v[i+j-1]+=a[i]*b[j]
    end
    v
end

function optimal(M, d, medium)
    m = first.(M)
    x = m[2]/m[1]
    obj(i) = m[i+3]-2*x*m[i+2]+x^2*m[i+1]
    v = [x^j for j in 0:d]
    # Short trials use the first cofactor column. Medium trials instead use
    # the evaluation functional at x as the right-hand side.
    a = [obj(i+j) for i in 0:d, j in 0:d]\(medium ? v : F[1; zeros(F, d)])
    den = dot(a, v)
    [round(BigInt, w*10^12/den)//big(10)^12 for w in a]
end

function filter_trial(M, n, d, medium)
    q = optimal(M, d, medium)
    function evaluate(f)
        sum(c*x for (c, (x, r)) in zip(f, M)), sum(abs(c)*r for (c, (x, r)) in zip(f, M))
    end
    f = convolution(q, q)
    z, r = evaluate(f)
    @assert z>r>=0
    e, dr = evaluate(vcat(F(0), f))
    x = e/z
    u, du = evaluate(convolution(f, [x^2, -2*x, F(1)]))
    q, x-19*n//4, (dr+abs(x)*r)/(z-r), (u+du)/(z-r)
end


function fraction(s)
    a = split(s, '/')
    @assert length(a) in (1, 2)
    d = length(a)==2 ? parse(BigInt, a[2]) : big(1)
    @assert d>0
    parse(BigInt, a[1])//d
end

function check_record(data, n, medium; computed = nothing)
    M = [Tuple(fraction.(row)) for row in data.moments]
    @assert length(M)==7 && all(t->length(t)==2 && t[2]>=0, M)
    if computed!==nothing
        for j in eachindex(M)
            M[j]==computed[j] || error("Moment $(j-1) mismatch at length $n")
        end
    end
    if medium
        @assert data.length==n && data.order==6 && length(data.filters)==3
    end
    for d in (medium ? (0, 1, 2) : (0, 2))
        rec = medium ? data.filters[d+1] : (d==0 ? data.raw : data.quadratic)
        medium && (@assert rec.order==d)
        q, e, r, v = filter_trial(M, n, d, medium)
        @assert fraction.(rec.q)==q && fraction(rec.energy)==e
        @assert fraction(medium ? rec.radius : rec.err)==r
        @assert fraction(medium ? rec.variance : rec.variance_upper)==v
    end
    println(
        "Verified ",
        isnothing(computed) ? "stored-moment filters" : "moments and filters",
        " at length ",
        n,
    )
end


readjson(file) = JSON3.read(read(file, String))
function singlet(root, n; readback = false)
    medium = n in (54, 80)
    @assert n in (16, 24, 36, 54, 80)
    dir = joinpath(root, medium ? "medium" : "short")
    D = medium ? 161 : (n==36 ? 121 : 96)
    name = "trial$(D)_$n"
    data = readjson(joinpath(dir, medium ? name*"_mom6.json" : "result"*name*".json"))
    readback && return check_record(data, n, medium)
    row = readjson(joinpath(dir, name*".json"))
    m = collect(row.multiplicities)
    @assert m==(medium ? [4, 7, 8, 7, 4, 1] : (D==96 ? [2, 4, 5, 4, 2, 1] : [3, 5, 6, 5, 3, 1]))
    @assert row.length==n && sum((2j+1)*m[j+1] for j in indices(m))==D
    X = trial(m, row.coefficients)
    medium && check_op(m, X, n)
    U = clusters(m, X, 6)
    M = fill((F(0), F(0)), 7)
    for q in 0:(2*(length(m)-1))
        K = Dict(key=>channel(m, q, v, key[2]) for (key, v) in U)
        vals = medium ? medium_moments(m, q, K, n) : short_moments(K, n)
        for i in eachindex(M)
            M[i] = M[i] .+ (2q+1) .* vals[i]
        end
        println("Length ", n, ", channel ", q)
        flush(stdout)
    end
    check_record(data, n, medium; computed = M)
end
