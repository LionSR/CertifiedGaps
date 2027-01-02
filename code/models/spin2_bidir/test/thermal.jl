@testset "singlet moments and a magnetic product basis" begin
    # Compare one invariant state to an explicit wavefunction, including
    # bond overlaps and the term that crosses the periodic seam.
    P = Pilot.PaperVTrials
    m = [1, 1, 1]
    t = S.HalfChain.Trials.templates([0, 1, 2])
    x = [(-1)^j*(6+j) for j in eachindex(t.pairs)]
    X = P.trial(m, x .* 2^42)
    A = S.HalfChain.Trials.tensors(t, sqrt(5).*x/32)
    psi = Float64[]
    for w in Iterators.product(ntuple(i -> 1:5, 6)...)
        push!(psi, tr(prod(A[j] for j in reverse(w))))
    end
    normalize!(psi)
    spin2 = spin(2)
    h = kron(spin2.z, spin2.z)
    z = kron(spin2.up, spin2.up')
    h += (z+z')/2
    tensor = reshape(psi, ntuple(i -> 5, 6))
    v = zero(tensor)
    for i in 1:6
        order = circshift(collect(1:6), i)
        y = h*reshape(permutedims(tensor, order), 25, :)
        v += permutedims(reshape(y, size(tensor)), invperm(order))
    end
    e = dot(psi, vec(v))
    variance = sum(abs2, vec(v)-e*psi)
    l, u, cap = Pilot.singlet_bounds(6, m, X)
    @test Float64(l)-1e-12 <= e+6*4.761248 <= Float64(u)+1e-12
    @test variance-1e-11 <= cap <= variance+1e-6
end

# Use integer amplitudes in the binomial gauge. A single spin-one
# virtual multiplet leaves just one common scale in the wave function.
function direct_moments()
    p = [Int128.(a) for a in S.HalfChain.Trials.intertwiner(1, 1)]
    @assert maximum(a -> maximum(abs, a), p) <= 16
    words = [x for x in Iterators.product(ntuple(i -> 0:4, 8)...) if sum(x) == 16]
    ids = Dict(x => j for (j, x) in enumerate(words))
    initial = [tr(prod(p[k+1] for k in x)) for x in words]
    dual = [big(w)*prod(binomial(4, k) for k in x) for (x, w) in zip(words, initial)]
    # Each step applies 4H+19n. A row sums to at most 8*(35+2*32)
    # in absolute value, so (3*16)^8 * 792^6 fits Int128.
    a = initial
    weights = BigInt[dot(dual, initial)]
    for _ in 1:6
        b = zero(a)
        for (r, x) in enumerate(words), i in 1:8
            j = mod1(i+1, 8)
            b[r] += (19+4*(x[i]-2)*(x[j]-2))*a[r]
            for (u, v) in ((i, j), (j, i))
                x[u] > 0 && x[v] < 4 || continue
                y = Base.setindex(Base.setindex(x, x[u]-1, u), x[v]+1, v)
                b[r] += 2x[u]*(4-x[v])*a[ids[y]]
            end
        end
        a = b
        push!(weights, dot(dual, a))
    end
    return [w//4^(j-1) for (j, w) in enumerate(weights)]
end

@testset "quadratic filter against exact eight-site moments" begin
    P = Pilot.PaperVTrials
    m = [1, 1]
    t = S.HalfChain.Trials.templates([0, 1])
    X = P.trial(m, [i == j == 2 ? 2^47 : 0 for (i, j) in t.pairs])
    clusters = P.clusters(m, X, 6)
    moments = fill((zero(P.F), zero(P.F)), 7)
    balanced = copy(moments)
    for j in 0:2
        blocks = Dict(k => P.channel(m, j, v, k[2]) for (k, v) in clusters)
        row = P.short_moments(blocks, 8)
        fast = P.medium_moments(m, j, blocks, 8)
        for i in eachindex(row)
            moments[i] = moments[i] .+ (2j+1) .* row[i]
            balanced[i] = balanced[i] .+ (2j+1) .* fast[i]
        end
    end
    exact = direct_moments()
    w, s = balanced[1]
    @test w > s
    for (i, (x, e)) in enumerate(balanced)
        y = exact[i]/exact[1]
        @test abs(x-w*y) <= e+s*abs(y)
    end
    z, r = moments[1]
    @test z > r
    for (i, (x, e)) in enumerate(moments)
        y = exact[i]/exact[1]
        @test abs(x-z*y) <= e+r*abs(y)
    end
    q, e, err, variance = P.filter_trial(moments, 8, 2, false)
    f = P.convolution(q, q)
    raw(k) = dot(f, exact[(1+k):(5+k)])/dot(f, exact[1:5])
    @test abs(raw(1)-38-e) <= err
    @test raw(2)-raw(1)^2 <= variance
end
