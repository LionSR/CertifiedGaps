using Random
function inserted_wave(g, m)
    (; n, k, base, matrices) = g
    eye = Matrix{ComplexF64}(I, length(m), length(m))
    seam = k == 0 ? eye : Diagonal((-1.0).^m)
    psi = ComplexF64[]
    for config in Iterators.product(ntuple(i -> 1:5, n)...)
        # The first tensor factor has the slowest index in a Kronecker product.
        terms = [j == 1 ? eye : zero(eye) for j in 1:base]
        for (r, s) in enumerate(reverse(config))
            phase = k == 0 ? (-1)^(r-1) : cispi(k*(r-1)/n)
            terms = [sum(terms[j-a]*matrices[s, a+1]*phase^a for a in 0:(j-1))
                     for j in 1:base]
        end
        push!(psi, tr(last(terms)*seam))
    end
    return psi
end

@testset "charged moments on four sites" begin
    F = Pilot.FiniteSpectra
    rng = Xoshiro(216072)
    m = collect(-2:2)
    charge = m .- transpose(m)
    sectors = Dict(q => findall(==(q), charge) for q in unique(charge))
    odd = Vector{ComplexF64}[]
    for k in (0, 5, 1)
        n = 4
        base = k == 0 ? 3 : 2
        T = k == 0 ? Float64 : ComplexF64
        A = [zeros(T, 5, 5) for i in 1:5, j in 1:base]
        for i in 1:5, a in 1:base, p in 1:5, h in 1:5
            charge[p, h] == i-4+a || continue
            A[i, a][p, h] = rand(rng, -16:16)/16
            if a > 1 && k > 0
                A[i, a][p, h] += im*rand(rng, -16:16)/16
            end
        end
        g = F.Trial(n, k, base, sectors, A)
        l, u = F.trial_interval(g)
        psi = normalize(inserted_wave(g, m))
        H, mag = small_seed(n, k == 0 ? 0.0 : pi)
        @test norm((mag .+ (base-1)) .* psi) < 1e-12
        @test l <= real(dot(psi, H*psi))-n*4.761248 <= u
        k > 0 && push!(odd, psi)
    end
    @test abs(dot(odd...)) < 1e-12
end
