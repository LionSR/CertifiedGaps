# Use the repository toolchain and mathlib build. All new oleans stay in a temporary directory.
const MODEL=normpath(joinpath(@__DIR__, "..", ".."))
const LEAN=normpath(joinpath(MODEL, "..", "..", "lean"))
const MODULES=(
    "Bounds",
    "Caps",
    "Residual",
    "Table",
    "Tail",
    "Scales",
    "Window",
    "Concentration",
    "Comparison",
    "PowerSums",
    "Gap",
    "Criterion",
    "Physical",
)

"""Check the model-local proof in dependency order and report its axiom dependencies."""
function check_lean()
    lean, deps = cd(LEAN) do
        strip(read(`lake env which lean`, String)),
        strip(read(`lake env printenv LEAN_PATH`, String))
    end
    cd(joinpath(MODEL, "src")) do
        mktempdir() do tmp
            mkdir(joinpath(tmp, "SpinTwo"))
            withenv("LEAN_PATH"=>joinpath(tmp)*":"*deps) do
                for name in MODULES
                    file=joinpath("SpinTwo", name)
                    out=joinpath(tmp, file*".olean")
                    println("Checking ", file)
                    flush(stdout)
                    run(`$lean -DwarningAsError=true -o $out $file.lean`)
                end
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_lean()
