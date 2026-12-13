read_json(file) = JSON3.read(read(file, String))

function interval(n, x, d, r)
    l, h, v=TIME[n]
    @assert d>=0 && l<=x-d<=x+d<=h && 0<=r<=v
end

# Compare with the literal thresholds from the supplied drivers, never evaluate source.
function caps(path)
    body=only(collect(eachmatch(r"(?ms)^caps=\{([^}]+)\}", read(path, String)))).captures[1]
    result=Dict{Int,Vector{Q}}()
    for m in eachmatch(r"(\d+):\(?(\d+)(?:,(\d+)\))?", body)
        n=parse(Int, m[1])
        @assert !haskey(result, n)
        result[n]=[parse(BigInt, s)//10^7 for s in m.captures[2:end] if !isnothing(s)]
    end
    result
end

function check_inputs(root, spectra)
    for (n, D) in ((16, 96), (24, 96), (36, 121))
        t=read_json(joinpath(root, "short", "resulttrial$(D)_$(n).json")).quadratic
        interval(n, exact(t.energy)+SHIFT*n, exact(t.err), exact(t.variance_upper))
    end
    for n in (54, 80)
        a=read_json(joinpath(root, "medium", "trial161_$(n)_mom6.json"))
        @assert a.length==n && a.order==6
        t=last(a.filters)
        interval(n, exact(t.energy)+SHIFT*n, exact(t.radius), exact(t.variance))
    end
    check_long(spectra)
    @assert first.(CHARGED_CAPS)==(16, 24, 36, 54, 80)
    for (n, q, u, v) in CHARGED_CAPS
        @assert all([q, u, v] .// 10^7 .<= TIME[n][4:end])
    end
    q=caps(joinpath(root, "quintets", "confirm.py"))
    c=caps(joinpath(root, "small_twists", "confirm.py"))
    for n in (16, 24, 36, 54, 80)
        @assert length(q[n])==1 && length(c[n])==2 && all([q[n]; c[n]] .<= TIME[n][4:end])
    end
    twists=read_json(joinpath(root, "twists", "bounds.json"))
    for n in (160, 256), (k, w) in zip((1, 3), TIME[n][4:end])
        @assert only(exact(r.upper) for r in twists if r.length==n && r.k==k)<=w
    end
    text=read(joinpath(root, "spatial", "verify_all.py"), String)
    lines=split(split(text, "\"\"\"")[4], '\n'; keepempty = false)
    table=Dict(Int(first(row(l)))=>row(l)[2:end] for l in lines)
    @assert length(table)==length(lines)
    for (beta, x) in SPACE
        @assert row(limits[beta])[1:6]==table[beta]
        y=table[beta]
        @assert length(y)==6 && x[1]<=y[1]<=y[2]<=x[2] && 0<=y[3]<=x[3]
        @assert all(y[4:end] .>= x[4:end]) && minimum(x[4:end])>0
    end
    @assert table[32][5]>=W32>0
    @assert row(limits[32])[5]==table[32][5]
end
