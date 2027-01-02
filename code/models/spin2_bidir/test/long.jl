# A periodic state on four sites, using the sibling's physical templates
# in place of the reduced transfer. The two virtual spins have opposite parity.
function physical_trial(x)
    Tr = Pilot.Spatial.HalfChain.Trials
    t = Tr.templates([1, 2])
    A = Tr.tensors(t, [sqrt(5)*x[i, j] for (i, j) in t.pairs])
    psi = [tr(a*b*c*d) for a in A, b in A, c in A, d in A]
    s = spin(2)
    h = kron(s.z, s.z)
    z = kron(s.up, s.up')
    h += (z+z')/2+Float64(Pilot.SHIFT)*I
    y = zero(psi)
    for i in 1:4
        order = circshift(collect(1:4), i)
        v = h*reshape(permutedims(psi, order), 25, :)
        y += permutedims(reshape(v, size(psi)), invperm(order))
    end
    return [dot(psi, psi), dot(psi, y), dot(y, y)]
end

@testset "long trial through the response term, compared on four sites" begin
    L = Pilot.Long
    R = L.R
    X = zeros(sum(R.mult), sum(R.mult))
    ids = first.(R.indices.(1:2))
    x = [0.59 0.24; -0.24 0.19]
    X[ids, ids] = x
    clusters = L.parts(X)
    values = zeros(3)
    count = 0
    for q in 0:4, p in (1, -1)
        meta = R.metadata(q, p)
        subset = [a+1 in ids && b+1 in ids for (_, _, a, b, _) in eachcol(meta)]
        meta = meta[:, subset]
        isempty(meta) && continue
        M = L.matrix(q, meta, X)
        z, V = eigen(Symmetric(M))
        result = L.evaluate(q, meta, M, clusters, 0.0, z, V)
        count += (2q+1)*result.n
        for mode in result.modes
            t, b, c, d, u = first.(mode)
            values .+= (2q+1) .* [t^4, 4t^2*b, 4*(t^2*c+2t*(d+u)+b^2)]
        end
    end
    @test count == 8^2
    exact = physical_trial(x)
    for (a, b) in zip(values, exact)
        @test a ≈ b rtol = 1e-10
    end
end

@testset "both spectral signs and omission checks" begin
    L = Pilot.Long
    M = diagm([-0.95, 0.1, 0.4, 0.91])
    cut, z, V = L.roots(M, 0)
    @test z == [-0.95, 0.91]
    @test_throws PosDefException L.cap(M, V[:, 1:1], cut, 1)
    @test_throws PosDefException L.cap(M, V[:, 2:2], cut, -1)
    @test_throws AssertionError L.isolated(V, z, cut, (; result = -M*V, rad = 0.0))
end
