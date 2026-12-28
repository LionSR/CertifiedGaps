# Review script: does the `norm` ball of umps_moments_arb.jl enclose ⟨ψ|ψ⟩ of the stored state?
# (It encloses 2^{N·K}⟨ψ|ψ⟩: the blocks are rescaled by 2^{-kK} although a k-site double-layer
# insertion of Ã = 2^K A carries 2^{2kK}. The factor cancels in the energy and the variance.)
# Also checks `make_plan` (the addition chain) for the production exponents by simulation.
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/norm_scale_check.jl FILE.json
include(joinpath(@__DIR__, "..", "umps_moments_arb.jl"))

function plan_ok(ms)
    have = Dict(1 => 1)                     # exponent => exponent actually held
    for (o, a, b) in make_plan(ms)
        (haskey(have, a) && haskey(have, b) && a + b == o) || return false
        have[o] = o
    end
    all(m -> haskey(have, m), ms)
end
println("plan valid for N = 56…1024: ", plan_ok([53, 61, 125, 253, 509, 1021]),
    "; ops: ", make_plan([53, 61, 125, 253, 509, 1021]))
println("plan valid for 2000 random exponent lists: ",
    all(plan_ok(rand(1:5000, rand(1:7))) for _ in 1:2000))

A, q2, info = read_state_exact(ARGS[1])
N = 6
res = ring_enclosures(A, q2, [N])
K = maximum(x -> iszero(x) ? 0 : trailing_zeros(denominator(x)), Iterators.flatten(A))
# exact ⟨ψ|ψ⟩ = Σ_w Tr(A_w)², by enumeration of the 3^N words
D = size(A[1], 1)
function words_trace2(A, N)
    P = [A[1], A[2], A[3]]
    for _ in 2:N÷2
        P = [p * a for p in P for a in A]
    end
    s = zero(Q)
    for L in P, R in P
        s += sum(L[i, j] * R[j, i] for i in 1:D, j in 1:D if !iszero(L[i, j]))^2
    end
    s
end
nrm = words_trace2(A, N)
lo, hi = endpoints(res[N].norm)
println("K = $K; exact ⟨ψ|ψ⟩ = ", Float64(nrm))
println("norm ball contains ⟨ψ|ψ⟩:            ", lo <= nrm <= hi)
println("norm ball contains 2^(N K) ⟨ψ|ψ⟩:    ", lo <= nrm * big(2)^(N * K) <= hi)
