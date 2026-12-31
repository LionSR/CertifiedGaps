include(joinpath(@__DIR__, "src", "Pilot.jl"))

function main(args)
    isempty(args) || args == ["--full"] || error("usage: check.jl [--full]")
    full = !isempty(args)
    Pilot.Spatial.reflection()
    path(name) = joinpath(@__DIR__, "results", name*".json")
    bounds(file) = Pilot.parse_rational.(Pilot.read_result(file)["bounds"])
    first = Pilot.check_seed(path("moments"); full)
    println("F(16,3) upper, units of 10^-8, direct ", ceil(BigInt, 10^8*first.direct),
            ", polynomial ", ceil(BigInt, 10^8*first.tighter))
    total = Pilot.RationalBig(28097//10000)
    @assert first.tighter <= total
    n, b = 16, 3
    linked = true
    for c in (5, 7, 10)
        time_file = path("time$n")
        space_file = path("trial$c")
        step = Pilot.check(space_file, c; full)
        @assert step.coupled <= step.target && step.n == n
        println("Separate displacement and mass bounds at beta = $c give ", step.result)
        println("Coupled comparison assuming F($n,$c) <= ", step.total,
                " gives F(", step.m, ",$c) <= ", step.coupled)
        if n == 16 || isfile(time_file)
            linked || error("missing intermediate thermal input")
            time = Pilot.check_time(time_file, n; full)
            @assert time.b == b && time.c == c && total <= time.total
            incoming = Pilot.thermal(total, b, c, bounds(time_file)).coupled
            @assert incoming <= step.total
            println("With the thermal trial, F($n,$c) <= ", incoming)
            joined = Pilot.comparison(c, bounds(space_file); incoming)
            @assert joined.coupled <= step.target
            total = joined.coupled
            println("With all preceding steps, F(", step.m, ",$c) <= ", total)
        else
            linked = false
        end
        n, b = step.m, c
    end
    println(full ? "Spectra and contractions replayed." : "Checked hashes and scalar arithmetic.")
    println("No gap certificate. The longer projected trace calculation remains open.")
end

main(ARGS)
