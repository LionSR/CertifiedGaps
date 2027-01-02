# Floating-point scan of the pressure comparison (diagnostic only, not part of the certificate):
# for several base inverse temperatures it prints the decay rate of the trace excess at the seed
# (with the momentum trials of the point, if it has any), the weakest interpolated gap, and the
# gap that each ring below the grid supports. The arguments after the point are twice the base
# inverse temperatures.
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_pressure/scripts/scan.jl Jperp_1 28 29 32
include(joinpath(@__DIR__, "..", "src", "LadderPressure.jl"))
using .LadderPressure: POINTS, Setup, Comparison, Source, Q, anchor, base_row, grid, inputs,
    shifted_trace, source, prepare_trial, ring_energy, lowest_upper, trial_data, PAD
using IntervalArithmetic

function scan(id, bases)
    p0 = POINTS[id]
    κ = source(p0).κ
    data = inputs(p0)
    stored = Dict(r.n => r for r in data)
    println("stored rings: ", sort!(collect(keys(stored)))); flush(stdout)
    for t0 in bases
        p = Setup(p0.source, p0.shift, Q(t0), p0.bridge, p0.start, p0.long, p0.seed, p0.beta,
            p0.tmax, p0.claim, p0.defects, p0.band, p0.per)
        g = grid(p)
        a0 = anchor(data, κ, p.base)
        base = Float64.(base_row(a0, p, g.lengths))
        band = Float64.(mid.(trial_data(id, p, g).weights))
        x, y = Comparison.search(g, base, band)
        a, _ = Comparison.propose_steps(g, base, band, Float64.(x), Float64.(y))
        e1, e2 = Comparison.seed_excess(g, a)
        times = Float64.(g.times)
        worst, at = Inf, 0
        for i in 1:length(g.lengths)-1
            l, h = g.lengths[i], g.lengths[i+1]
            l == p.seed && break
            gap = maximum(j -> -log(expm1(h / l * log1p(a[i, j])) / 3) / times[j],
                eachindex(times))
            gap < worst && ((worst, at) = (gap, l))
        end
        println("base $t0: caps ", Float64.(a0.caps), ", excess ", e1, " ", e2,
            ", rates ", -log(2 * e1) / p.beta, " ", -log(2 * e2) / p.beta,
            ", weakest interpolation ", worst, " at ", at); flush(stdout)
    end
    trial = prepare_trial(Source.read_trial(p0.source), Source.couplings(source(p0).coupling),
        2PAD)
    for u in p0.bridge
        a = anchor(data, κ, u)
        for n in 10:2:p0.start-2
            e = haskey(stored, n) ? lowest_upper(stored[n]) : ring_energy(trial, n)
            r = Float64(sup(exp(interval(BigFloat, u * (e + n * κ))) * shifted_trace(a, n) - 1))
            println("bridge u = $u, n = $n: energy/n + κ = ", Float64(e / n + κ),
                ", gap > ", -log(r / 3) / Float64(u)); flush(stdout)
        end
    end
end

scan(ARGS[1], [Q(parse(Int, x), 2) for x in ARGS[2:end]])   # arguments: twice the base
