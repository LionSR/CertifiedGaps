# The incoming ceilings in the projected comparison remain assumptions.
include(joinpath(@__DIR__, "src", "Pilot.jl"))

function main(args)
    isempty(args) || args == ["--full"] || error("usage: check.jl [--full]")
    full = !isempty(args)
    Pilot.Spatial.reflection()
    for b in (5, 7)
        path = joinpath(@__DIR__, "results", "trial$b.json")
        step = Pilot.check(path, b; full)
        println("beta = $b, ", step.n, " to ", step.m,
                ", assuming F <= ", step.total, ", obtain F <= ", step.result)
        println("Reference ceiling ", step.target, " met: ", step.result <= step.target)
    end
    println(full ? "Auxiliary spectra replayed." : "Checked hashes and scalar arithmetic.")
    println("No gap certificate. The incoming projected trace bounds remain open.")
end

main(ARGS)
