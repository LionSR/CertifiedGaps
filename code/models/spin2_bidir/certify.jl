# Recompute the numerical inputs to the projected trace theorem. Read only
# trial tensors from the previous study, never the saved moment enclosures.
include(joinpath(@__DIR__, "src", "Pilot.jl"))

include(joinpath(@__DIR__, "src", "ProjectedGap.jl"))
const STUDIES = (ProjectedGap.STUDIES..., "certificate")

function rebuild(name, directory)
    data(x) = Pilot.read_result(joinpath(@__DIR__, "results", x*".json"))
    path = joinpath(directory, name*".json")
    if name == "certificate"
        ProjectedGap.record(directory)
    elseif name == "moments"
        Pilot.save_seed(path)
    elseif name == "bulk"
        Pilot.Bulk.record(path, data(name)["trial"])
    elseif name == "long"
        Pilot.Long.record(path, data("bulk")["trial"])
    elseif name == "middle"
        Pilot.Middle.record(path, data(name)["trial"])
    elseif name == "twists"
        d = data(name)
        Pilot.Twists.record(path, d["trial"], d["probe"], Pilot.Long.ceilings())
    elseif startswith(name, "time")
        Pilot.save_time(path, data(name)["trial"])
    else
        Pilot.record(data(name)["trial"], path)
    end
    println("Wrote ", path)
    flush(stdout)
end

function main(args)
    isempty(args) && error("usage: certify.jl OUTPUT_DIRECTORY [STUDY...]")
    directory = first(args)
    names = length(args) == 1 ? STUDIES : args[2:end]
    all(in(STUDIES), names) || error("unknown study, choose from ", STUDIES)
    Pilot.Spatial.reflection()
    for name in names
        GC.gc()
        rebuild(name, directory)
    end
end

main(ARGS)
