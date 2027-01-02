"""
Floating-point search for spatial transfer trials of the spin-2 Heisenberg chain.

The only external inputs are in the sibling spin2 directory. In particular we use
its angular momentum conventions and dyadic block constructor, without the native
kernels or the trial archive of Paper V.
"""
module Spatial

using LinearAlgebra

include("HalfChain.jl")
include(joinpath(HalfChain.SPIN2, "scripts", "paper_v", "transfer", "run.jl"))
const R = Transfer
const SHIFT = 4.7612463

# Reduced matrix elements in the convention of Transfer.tensors. Signed indices
# allow us to store and differentiate only independent real entries.
function layout(s, l)
    ids = zeros(Int, length(s), length(s))
    pairs = Tuple{Int,Int}[]
    for i in eachindex(s), j in i:length(s)
        l in R.spins(s[i], s[j]) || continue
        push!(pairs, (i, j))
        ids[i, j] = length(pairs)
        ids[j, i] = R.parity(s[i]-s[j])*length(pairs)
    end
    return (; ids, pairs)
end

"""Pack a boundary in the order of the diagonal energies, then the rank-one entries."""
function initial(b)
    pairs = layout(b.s, 1).pairs
    x = [b.q; [b.T[i, j] for (i, j) in pairs]]
    return (; s = b.s, x)
end

"""Round an auxiliary boundary to the dyadic grid used by the spin-2 angular code."""
function dyadic(trial)
    (; s, x) = trial
    n = length(s)
    a = round.(Int, x .* 2.0^42)
    q = a[1:n]
    all(y -> -(128<<42) < y < (128<<42), q) || error("energy outside grid")
    t = R.tensors(s, 1, a[(n+1):end])
    return (; s, t, q)
end

function sectors(s, k)
    return (T for j in 0:(2maximum(s)+2k) for p in (1, -1) for
            T in (R.table(s, k, j, p),) if T.n > 0)
end

"""Full floating-point heat trace in total-spin and reflection sectors."""
function logmoment(boundary, k, beta)
    (; s, t, q) = boundary
    z = 0.0
    c = -Inf
    count = 0
    for T in sectors(s, k)
        H = R.matrix(T, T, t; q)
        w = eigvals!(Symmetric(Matrix(H)))
        if last(w) > c
            z *= exp(beta*(c-last(w)))
            c = last(w)
        end
        z += (2T.J+1)*sum(y -> exp(beta*(y-c)), w)
        count += (2T.J+1)*length(w)
    end
    count == sum(2s .+ 1)^2*5^k || error("incomplete decomposition")
    return beta*(c-SHIFT*k)+log(z)
end

"""Compute the Rayleigh quotient and variance from the three auxiliary heat traces."""
function moments(trial, beta)
    b = dyadic(trial)
    a, y, z = (logmoment(b, k, beta) for k in 0:2)
    return (; rayleigh = exp(y-a), variance = exp(z-a)-exp(2*(y-a)))
end

include("Search.jl")
include("Modes.jl")
include("TraceBounds.jl")
include("Krylov.jl")
include("ModeBounds.jl")
include("Reflection.jl")

end
