# Floating-point proposals only. No output of the optimization is trusted.
using Printf
using CertifiedGaps.Results: write_result
include(joinpath(@__DIR__, "..", "src", "Spatial.jl"))

function progress(i, r, d)
    i % 10 == 0 || return
    @printf("step %d, Rayleigh %.10f, gradient norm %.4g\n", i, r, d)
    flush(stdout)
end

function main(args)
    length(args) == 4 || error("usage: search.jl MULTIPLETS STEPS BETA OUTPUT")
    n, steps, beta = parse.(Int, args[1:3])
    path = args[4]
    h = Spatial.HalfChain.boundary()
    x = Spatial.initial(Spatial.HalfChain.truncate_boundary(h, n))
    println("Float64, D = ", sum(2x.s .+ 1), ", beta = ", beta)
    y = Spatial.optimize(x, beta, steps; report = progress)
    extended = y
    if beta == 22
        n, steps = 24, 65
        z = Spatial.initial(Spatial.HalfChain.truncate_boundary(h, n))
        y = Spatial.optimize(z, beta, steps; report = progress)
    end
    modes = Spatial.proposals(y, beta)
    for (name, m) in zip(("quintet", "negative", "positive"), modes)
        @printf("%s %.10f, margin %.5g\n", name, m.value, m.margin)
    end
    dyad(v) = string.(round.(Int, v .* 2.0^42))
    trial = Dict{String,Any}(
        "beta" => string(beta),
        "multiplets" => string(n),
        "steps" => string(steps),
        "spins" => string.(y.s),
        "q" => dyad(y.x[1:n]),
        "T" => dyad(y.x[(n+1):end]),
        "X2" => dyad(modes[1].x),
        "W" => dyad(modes[2].x),
        "Wp" => dyad(modes[3].x),
    )
    if beta == 22
        k = length(extended.s)
        trial["extended"] = [string.(extended.s), dyad(extended.x[1:k]),
                             dyad(extended.x[(k+1):end])]
    end
    write_result(path, trial)
end

main(ARGS)
