# Usage: julia --project=code/julia code/models/spin2/scripts/paper_v/run.jl ROOT [stages...]
# ROOT is the extracted, unmodified Spin2Proof directory. Default: fast arithmetic only.
using SHA
include("scalar/Scalar.jl")

const STAGES = [
    "seed",
    "quintets",
    "small_twists",
    "short",
    "medium",
    "twists",
    "long",
    "spatial",
    "bounds",
]

function archive(root)
    file=joinpath(root, "SHA256SUMS")
    digest="aa185625ff5b5516385e307bb2f2886b7277f637306ccf91be782d47793d31c9"
    @assert bytes2hex(sha256(read(file)))==digest
    for line in eachline(file)
        expected, name=split(line, "  "; limit = 2)
        bytes2hex(sha256(read(joinpath(root, name))))==expected ||
            error("modified input: $name")
    end
end

function bounds(root, spectra)
    Scalar.check_inputs(root, spectra)
    solver=Scalar.finite()
    printed=Scalar.finite(true)
    gaps=Scalar.continuation()
    println(
        "Solver: Fκ(256,32) ≤ ",
        solver.values[end-1],
        ", Fκ(256,72) ≤ ",
        last(solver.values),
    )
    println("After shift: Fa(256,72) ≤ ", solver.shifted)
    println("Appendix A: Fa(256,72) ≤ ", printed.shifted)
    println("Minimum refined comparison slack ≥ ", minimum(gaps))
    println("Scalar checks passed conditional on matrix enclosures and the analytic argument.")
end

"""Replay selected stages serially, failing on any process error or changed input."""
function main(args)
    isempty(args) && error("expected Spin2Proof directory followed by optional stage names")
    root=abspath(args[1])
    stages=length(args)==1 ? ["bounds"] : args[2:end]==["--full"] ? STAGES : args[2:end]
    issubset(stages, [STAGES; "filters"]) || error("unknown stage in $stages")
    archive(root)
    ENV["OPENBLAS_NUM_THREADS"]="1"
    spectra=joinpath(root, "long", "spectra")
    for stage in stages
        println("Running ", stage)
        flush(stdout)
        if stage=="bounds"
            bounds(root, spectra)
            continue
        end
        dir=stage in STAGES[1:3] ? "seed" : stage in ("long", "spatial") ? "transfer" : "trials"
        script=joinpath(@__DIR__, dir, "run.jl")
        project=dirname(Base.active_project())
        extra=String[]
        if stage=="long"
            spectra=joinpath(mktempdir(), "spectra")
            push!(extra, spectra)
        end
        run(
            `$(Base.julia_cmd()) --startup-file=no --project=$project $script $root $stage $extra`,
        )
        stage=="long" && Scalar.check_long(spectra)
    end
    println("Checked stages: ", join(stages, ", "))
end

abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
