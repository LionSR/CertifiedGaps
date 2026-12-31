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
