# Product basis with one twisted seam. This calculation uses neither
# distributed twists nor momentum orbits nor an antiunitary reflection.
function small_seed(n, theta)
    t = spin(2)
    site(i, a) = kron((j == i ? a : t.id for j in 1:n)...)
    Z = [site(i, t.z) for i in 1:n]
    P = [site(i, t.up) for i in 1:n]
    H = zeros(ComplexF64, 5^n, 5^n)
    for i in 1:n
        j = mod1(i+1, n)
        x = P[i]*P[j]'*cis(i == n ? theta : 0.0)
        H += Z[i]*Z[j]+(x+x')/2
    end
    H += (n*4.761248)*I
    m = diag(sum(Z))
    return H, m
end

@testset "distributed twists versus a single seam" begin
    F = Pilot.FiniteSpectra
    for n in 2:3
        o = F.basis(n)
        abc, cd = Float64[], Float64[]
        for (j, theta) in enumerate((0.0, pi, 2pi/3))
            H, mag = small_seed(n, theta)
            T = exp(-3H)
            push!(abc, real(tr(T)))
            push!(cd, real(dot((-1.0).^mag, diag(T))))
            for m in 0:(2n)
                ids = findall(==(m), mag)
                want = eigvals(Hermitian(H[ids, ids]))
                got = Float64[]
                for k in 0:(n-1)
                    a = F.assemble(o, m, k, j-1)
                    isempty(a) || append!(got, eigvals(Symmetric(Matrix(a))))
                end
                @test sort!(got) ≈ want atol = 1e-11
            end
        end
        v = (abc[1]/12+abc[2]/4+2abc[3]/3, abc[1]/12+abc[2]/4-abc[3]/3,
             (cd[1]-cd[2])/8)
        for (x, t) in zip(v, F.moments(n))
            @test first(t) <= x <= last(t)
        end
    end
end
