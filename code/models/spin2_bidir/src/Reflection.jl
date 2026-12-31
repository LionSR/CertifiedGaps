using CertifiedGaps.Spins: integer_cartesian_generators

"""
Verify the spin-two generators in an orthogonal rational basis.

The orthonormal generators are D^(1/2) L D^(-1/2). Checking the commutators,
Casimir and skew symmetry before this change of basis avoids square roots.
"""
function reflection()
    basis = [
        BigInt[1 0 0; 0 -1 0; 0 0 0],
        BigInt[1 0 0; 0 1 0; 0 0 -2],
        BigInt[0 1 0; 1 0 0; 0 0 0],
        BigInt[0 0 1; 0 0 0; 1 0 0],
        BigInt[0 0 0; 0 0 1; 0 1 0],
    ]
    @assert all(b -> issymmetric(b) && iszero(tr(b)), basis)
    D = Diagonal(BigInt[2, 6, 2, 2, 2])
    @assert [dot(a, b) for a in basis, b in basis] == D
    L = Matrix{Rational{BigInt}}[]
    for J in integer_cartesian_generators()
        Y = [J*b-b*J for b in basis]
        X = [dot(a, y)//dot(a, a) for a in basis, y in Y]
        for j in eachindex(basis)
            @assert sum(basis[i]*X[i, j] for i in eachindex(basis)) == Y[j]
        end
        @assert D*X == -X'*D
        push!(L, X)
    end
    for (i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2))
        @assert L[i]*L[j]-L[j]*L[i] == -L[k]
    end
    @assert sum(X*X for X in L) == -6I
    bond = sum(kron(-im*X, -im*X) for X in L)
    @assert -bond == sum(kron(X, conj(X)) for X in L)
    return (; L, D)
end
