"""
Construct a spatial trial from a spin-2 ground-state tensor.

This module only proposes variational parameters. None of its floating-point
estimates may be used directly for a certificate.
"""
module HalfChain

using JSON3, LinearAlgebra

const SPIN2 = joinpath(@__DIR__, "..", "..", "spin2")
include(joinpath(SPIN2, "src", "Trials.jl"))

# Every spin-j block of a scalar is a multiple of the identity on the magnetic
# index. Retain all multiplicity indices, including off-diagonal entries.
function reduce_scalar(t, a)
    return [a[first(t.ranges[j]), first(t.ranges[k])] for (j, k) in t.singlets]
end

# The magnetic m=0 entry determines the rank-one reduced coefficient
# between adjacent spins. At equal spins use the top m instead.
function reduce_vector(t, z)
    r = length(t.spins)
    a = zeros(r, r)
    for (i, j) in enumerate(t.spins), (h, k) in enumerate(t.spins)
        abs(j-k) <= 1 <= j+k || continue
        m = j == k ? j : 0
        v = z[first(t.ranges[i])+j+m, first(t.ranges[h])+k+m]
        J = max(j, k)
        c = j == k ? sqrt(j*(j+1)*(2j+1))/j : sign(j-k)*sqrt(J*(2J-1)*(2J+1))/J
        a[i, h] = v*c
    end
    return a
end

function edge_operators(t, tensors)
    A = tensors
    z = sum((i-3)*A[i]*A[i]' for i in 1:5)
    ladder(i) = sqrt(6-(i-3)*(i-2))
    plus = sum(ladder(i)*A[i+1]*A[i]' for i in 1:4)
    zz = sum((i-3)*A[i]*z*A[i]' for i in 1:5)
    pm = sum(ladder(i)*A[i+1]*plus'*A[i]' for i in 1:4)
    return reduce_vector(t, z), reduce_scalar(t, zz+(pm+pm')/2)
end

"""
Return the half-chain energy, edge spin and density on the virtual multiplicity spaces.

The singular equation for the energy is solved with a rank-one gauge term. This
fixes its additive constant by requiring zero expectation in the left fixed point.
"""
function boundary()
    name = "trial-295-symmetric-certificate.json"
    data = JSON3.read(read(joinpath(SPIN2, "results", name), String))
    s = collect(Int, data.virtual_spins)
    t = Trials.templates(s)
    x = Trials.canonicalize(t, parse.(Float64, data.integer_parameters) .* t.norms)
    eig = eigen(Trials.singlet_transfer(t, x)')
    i = argmax(real.(eig.values))
    y = real.(eig.vectors[:, i])
    x ./= sqrt(real(eig.values[i]))
    transfer = Trials.singlet_transfer(t, x)
    id = Float64[a == b for (a, b) in t.singlets]
    norm(transfer*id-id) < 1e-8 || error("tensor is not right canonical")
    y ./= dot(y, id)
    spin, bond = edge_operators(t, Trials.tensors(t, x))
    energy = dot(y, bond)
    q = (I-transfer+id*y') \ (bond-energy*id)
    abs(dot(q, y)) < 1e-8 || error("half-chain gauge failure")
    h = zeros(length(s), length(s))
    density = zero(h)
    for ((j, k), z, w) in zip(t.singlets, q, y)
        h[j, k] = z
        density[j, k] = w/(2s[j]+1)
    end
    return (; s, h, spin, density, energy)
end

function diagonalize(s, a)
    u = zero(a)
    d = zeros(length(s))
    for j in unique(s)
        ids = findall(==(j), s)
        d[ids], u[ids, ids] = eigen(Symmetric(a[ids, ids]))
    end
    return d, u
end

"""
Choose complete multiplets by Schmidt weight or by the compressed energy.
Return the negative half-chain Hamiltonian and reduced vector in an energy basis.
"""
function truncate_boundary(b, count; by_energy = false)
    1 <= count <= length(b.s) || throw(ArgumentError("invalid number of multiplets"))
    w, U = diagonalize(b.s, by_energy ? b.h : -b.density)
    idx = sortperm(w)[1:count]
    s = b.s[idx]
    V = U[:, idx]
    d, W = diagonalize(s, V'*b.h*V)
    V = V*W
    return (; s, q = minimum(d) .- d, T = V'*b.spin*V)
end

end
