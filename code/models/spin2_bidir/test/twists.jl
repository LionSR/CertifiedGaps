# The archive reader fixes the multiplicities to dimensions 121 and 137.
# Use the same elementary operators with one copy each of spins zero to two.
function tiny_links(x, y)
    P = Pilot.PaperVTrials
    m = [1, 1, 1]
    blocks(v, l) = Dict((a-1, b-1) => fill(round(Int, v[a, b]*2.0^47), 1, 1)
                        for a in 1:3 for b in 1:3 if l in P.spins(a-1, b-1))
    K = P.clusters(m, blocks(x, 2), 1)
    E = Dict(q => P.channel(m, q, K[0, 0], 0) for q in 0:4)
    H = Dict(q => P.channel(m, q, K[1, 1], 1) for q in 0:4)
    neighbors = Dict(q => [p for p in 0:4 if P.adj(q, p)] for q in 0:4)
    op(t) = Dict((q, p) => P.basic(m, blocks(y, 1), q, p, t) for q in 0:4
                 for p in neighbors[q])
    U, V, G = op(:U), op(:V), op(:G)
    O = Dict((q, p) => P.blend([g*E[p], P.scale(E[q]*g, -1)]) for ((q, p), g) in G)
    combine(A, B) = Dict((q, p, s) => a*B[p, s] for ((q, p), a) in A for s in neighbors[p])
    return (; E, H, U, V, O, neighbors, UV = combine(U, V), OU = combine(O, U))
end

function direct_link(x, y, k)
    Tr = Pilot.Spatial.HalfChain.Trials
    R = Pilot.Spatial.R
    t = Tr.templates([0, 1, 2])
    A = Tr.tensors(t, [sqrt(5)*x[i, j] for (i, j) in t.pairs])
    Y = zeros(t.D, t.D)
    for (a, (i, m)) in enumerate(t.labels), (b, (j, l)) in enumerate(t.labels)
        m == l+1 && 1 in R.spins(i, j) || continue
        p, w = R.raw(i, j, 1)
        c = R.choose(j, l)//R.choose(i, m)
        Y[a, b] = y[i+1, j+1]*p[m, l]*sqrt(Float64(c/w))
    end
    F = Diagonal([R.parity(m) for (_, m) in t.labels])
    psi = zeros(ComplexF64, 5, 5, 5, 5)
    for s in CartesianIndices(psi), d in 0:3
        v = Matrix(F)
        for i in 1:4
            i == d+1 && (v = v*Y)
            v = v*A[s[i]]
        end
        psi[s] += cispi((4+k)*d/4)*tr(v)
    end
    normalize!(psi)
    z = spin(2)
    L = kron(z.up, z.up')
    e = 0.0
    for d in 0:3
        h = kron(z.z, z.z)+(iszero(d) ? -1 : 1)*(L+L')/2
        order = circshift(collect(1:4), 1-d)
        v = reshape(permutedims(psi, order), 25, :)
        e += real(dot(v, h*v))
    end
    return e+4Float64(Pilot.SHIFT)
end

@testset "twisted virtual links in a magnetic product basis" begin
    x = [0 0 2; 0 5 1; 2 -1 3]/8
    y = [0 1 0; -3 1 -2; 0 -4 1]/8
    L = tiny_links(x, y)
    for k in (1, 3)
        e, r = Pilot.PaperVTrials.charge_energy(L, 4, k, true)
        @test r < 1//10^7
        @test abs(Float64(e)-direct_link(x, y, k)) < Float64(r)+1e-11
    end
end

@testset "terminal comparisons at the limiting trial values" begin
    rows = Pilot.Long.ceilings()
    bounds = Pilot.Scalar.row(".12545 .27685 .10727 .18906 .970242")
    a, b, c = Pilot.Twists.compare(rows, bounds)
    @test a < 1257//1000
    @test b <= 13588458//10000000
    @test c <= 10717603//10000000
    bounds[5] = 9//10
    @test_throws AssertionError Pilot.Twists.compare(rows, bounds)
    @test_throws AssertionError Pilot.Middle.parameters(Any[])
    @test_throws AssertionError Pilot.Twists.parameters([["1"] for _ in 1:5])
end

@testset "transverse twist cost by total magnetization" begin
    s = spin(2)
    a = kron(s.up, s.up')
    H = (a+a')/2
    m = diag(kron(s.z, s.id)+kron(s.id, s.z))
    for (i, v) in enumerate((sqrt(22), (3+sqrt(33))/2, sqrt(12), 2, 0))
        for sign in (-1, 1)
            ids = findall(==(sign*(i-1)), m)
            @test opnorm(H[ids, ids]) ≈ v atol = 1e-12
        end
    end
end

@testset "bound and trial fingerprints" begin
    rows = Pilot.Long.ceilings()
    mktempdir() do directory
        file = joinpath(directory, "changed.json")
        for (name, check) in (("middle", p -> Pilot.Middle.check(p, rows[1])),
                              ("twists", p -> Pilot.Twists.check(p, rows)))
            data = Pilot.read_result(joinpath(@__DIR__, "..", "results", name*".json"))
            Pilot.write_result(file, data)
            @test !isnothing(check(file))
            data["bounds"][1] = "0"
            Pilot.write_result(file, data)
            @test_throws AssertionError check(file)
        end
        a = Pilot.read_result(joinpath(@__DIR__, "..", "results", "bulk.json"))
        t = a["trial"]
        long = joinpath(@__DIR__, "..", "results", "long.json")
        @test Pilot.Long.check(long, t) == rows
        t[2][1][1] = string(parse(BigInt, t[2][1][1])+1)
        @test_throws AssertionError Pilot.Long.check(long, t)
    end
end
