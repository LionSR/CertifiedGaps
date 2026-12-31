@testset "directional derivatives of thermal trials" begin
    G = Pilot.ThermalSearch
    rng = Xoshiro(216073)
    function check_gradient(loss, x)
        v = normalize(randn(rng, length(x)))
        e = 1e-6
        _, d = loss(x)
        slope = (first(loss(x+e*v))-first(loss(x-e*v)))/(2e)
        @test dot(v, d) ≈ slope atol = 2e-6 rtol = 1e-6
    end
    s = [0, 1, 2]
    A = [2 in S.R.spins(i, j) ? randn(rng) : 0.0 for i in s, j in s]
    g = (; tabs = [G.channels(s, q) for q in 0:4], c = G.coupling(s))
    check_gradient(x -> G.energy(g, reshape(x, size(A)), 6), vec(A))
    for k in (0, 1, 7)
        trial, entries, _ = G.initial_charges(s, 6, k, A, ones(length(s)))
        x, _, loss = G.coordinates(trial, entries)
        check_gradient(loss, x)
    end
end
