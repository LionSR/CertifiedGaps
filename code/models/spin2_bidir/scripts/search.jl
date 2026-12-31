# Floating-point proposals only. No output of the optimization is trusted.
using Printf
include(joinpath(@__DIR__, "..", "src", "Spatial.jl"))

function progress(i, r, d)
    i % 10 == 0 || return
    @printf("step %d, Rayleigh %.10f, gradient norm %.4g\n", i, r, d)
    flush(stdout)
end

function main(args)
    n, steps, betas... = parse.(Int, args)
    isempty(betas) && error("usage: search.jl MULTIPLETS STEPS BETA [BETA ...]")
    h = Spatial.HalfChain.boundary()
    x = Spatial.initial(Spatial.HalfChain.truncate_boundary(h, n))
    for beta in betas
        println("Float64, D = ", sum(2x.s .+ 1), ", beta = ", beta)
        y = Spatial.optimize(x, beta, steps; report = progress)
        r = Spatial.moments(y, beta)
        @printf("Rayleigh %.10f, variance %.9g\n", r.rayleigh, r.variance)
        for (name, m) in pairs(Spatial.modes(y, beta))
            @printf("%s %.10f %.10f\n", name, m.low.value, m.high.value)
        end
        flush(stdout)
    end
end

main(ARGS)
