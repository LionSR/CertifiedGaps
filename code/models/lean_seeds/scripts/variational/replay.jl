# Checks the one-sided Ising seeds with Lean: compiles `OneSided.lean` against the built library
# and then every generated point (or those named on the command line), one at a time, and fails
# unless each `gap` theorem depends on the three standard axioms only.
#   lake exe cache get && lake build SeedKernel.Ising.Bridge CertifiedGaps.Ring.Variational
#   julia code/models/lean_seeds/scripts/variational/replay.jl [g_1_4_h_1_10 ...]
# About one minute and 7 GB of memory per point.
const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", "..", ".."))
const POINTS = normpath(joinpath(@__DIR__, "..", "..", "results", "variational", "ising"))
const AXIOMS = "depends on axioms: [propext, Classical.choice, Quot.sound]"

function main(names)
    isempty(names) && (names = [f[1:(end - 5)] for f in readdir(POINTS) if endswith(f, ".lean")])
    path = readchomp(Cmd(`lake env printenv LEAN_PATH`; dir = REPO))
    failed = String[]
    mktempdir() do dir
        env = "LEAN_PATH" => "$path:$dir"
        lean = readchomp(Cmd(`lake env which lean`; dir = REPO))
        run(addenv(`$lean --root=$(@__DIR__) -o $dir/OneSided.olean $(@__DIR__)/OneSided.lean`,
            env))
        for name in names
            t = @elapsed out = read(ignorestatus(addenv(
                `$lean --root=$POINTS $POINTS/$name.lean`, env)), String)
            ok = occursin("'OneSided.$name.gap' $AXIOMS", out) && !occursin("error", out)
            println(name, ok ? " proved" : " FAILED", " (", round(Int, t), " s)")
            ok || (push!(failed, name); println(out))
            flush(stdout)
        end
    end
    isempty(failed) || error("not proved: $(join(failed, ", "))")
end

main(ARGS)
