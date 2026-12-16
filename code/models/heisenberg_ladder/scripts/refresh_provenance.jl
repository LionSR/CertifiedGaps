# Provenance-only refresh of the n₀ = 4 results (no recomputation).
#
#   julia --project=code/julia code/models/heisenberg_ladder/scripts/refresh_provenance.jl REV
#   julia --project=code/julia code/models/heisenberg_ladder/scripts/refresh_provenance.jl \
#       --verify REV
#
# Adding model-local sources (src/RitzSeeds.jl and the coupled-seed hooks in certify.jl,
# check.jl, src/HeisenbergLadder.jl, src/suite.jl) changes the model-local source hashes
# recorded by results/suite.json and the five n₀ = 4 certificates results/certificate_J*.json.
# Regenerating them with certify.jl on another platform can move `verified_eigen` radii in
# their last bits (LAPACK eigenvector variation). This script instead reads each file at git
# revision REV and rewrites only provenance metadata:
#   - `metadata.source_sha256` and `metadata.core_sha256` from `Results.model_provenance`;
#   - `metadata.provenance_refresh`: this script, REV, and UTC timestamp.
# Every other JSON value (seeds, defects, chains, bounds, exclusions, continuations, run
# records) is kept unchanged from REV, and `--verify REV` checks that no non-provenance leaf
# differs from REV.
using CertifiedGaps.Results: read_result_bytes, write_result, model_provenance
using JSON3, Dates

const MODEL_DIR = normpath(joinpath(@__DIR__, ".."))
const RESULTS_DIR = joinpath(MODEL_DIR, "results")
const REPO = normpath(joinpath(MODEL_DIR, "..", ".."))
const DATA = "data/models/heisenberg_ladder"
const SCRIPT = "models/heisenberg_ladder/scripts/refresh_provenance.jl"

"The n₀ = 4 certificates (every certificate except the coupled `_n0_6_` ones)."
certificates() = sort!(filter(f -> occursin(r"^certificate_J.*\.json$", f) &&
                                   !occursin("_n0_", f), readdir(RESULTS_DIR)))

"Mutable JSON object preserving key order so diffs show only provenance lines."
struct Ordered <: AbstractDict{String,Any}
    order::Vector{String}
    values::Dict{String,Any}
end
Base.length(d::Ordered) = length(d.order)
Base.haskey(d::Ordered, k) = haskey(d.values, k)
Base.getindex(d::Ordered, k) = d.values[k]
Base.get(d::Ordered, k, default) = get(d.values, k, default)
Base.iterate(d::Ordered, i = 1) =
    i > length(d.order) ? nothing : (d.order[i] => d.values[d.order[i]], i + 1)
function Base.setindex!(d::Ordered, v, k)
    haskey(d.values, k) || push!(d.order, k)
    d.values[k] = v
    return d
end

ordered(x::JSON3.Object) = Ordered([String(k) for k in keys(x)],
    Dict{String,Any}(String(k) => ordered(v) for (k, v) in x))
ordered(x::JSON3.Array) = Any[ordered(v) for v in x]
ordered(x) = x

revision_text(rev, name) = read(Cmd(`git show $rev:$DATA/$name`; dir = REPO), String)
at_revision(rev, name) = JSON3.read(revision_text(rev, name), Dict{String,Any})
ordered_at_revision(rev, name) = ordered(JSON3.read(revision_text(rev, name)))
current(name) = JSON3.read(String(read_result_bytes(joinpath(RESULTS_DIR, name))),
    Dict{String,Any})

function provenance_key(path)
    return length(path) >= 2 && path[1] == "metadata" &&
           path[2] in ("source_sha256", "core_sha256", "provenance_refresh")
end

function differences!(out, a, b, path = String[])
    if a isa AbstractDict && b isa AbstractDict
        for k in union(keys(a), keys(b))
            p = [path; String(k)]
            haskey(a, k) && haskey(b, k) ? differences!(out, a[k], b[k], p) : push!(out, p)
        end
    elseif a isa AbstractVector && b isa AbstractVector
        length(a) == length(b) || return push!(out, path)
        for (i, (x, y)) in enumerate(zip(a, b))
            differences!(out, x, y, [path; string(i)])
        end
    else
        (typeof(a) == typeof(b) && isequal(a, b)) || push!(out, path)
    end
    return out
end

leaves(x) = x isa AbstractDict ? sum(leaves, values(x); init = 0) :
    x isa AbstractVector ? sum(leaves, x; init = 0) : 1

function verify(rev)
    for name in [certificates(); "suite.json"]
        old, new = at_revision(rev, name), current(name)
        diff = differences!(Vector{String}[], old, new)
        bad = filter(!provenance_key, diff)
        changed = sort!(unique(join(p[1:min(end, 2)], ".") for p in diff))
        println(rpad(name, 36), "values = ", leaves(old), ", equal to $rev except ",
            length(diff), " provenance leaves (", join(changed, ", "), ")")
        isempty(bad) || error("$name: non-provenance values differ from $rev: " *
                              join(join.(bad, "."), ", "))
    end
    println("every non-provenance value equals $rev")
end

function refresh!(data, rev, sha)
    prov = model_provenance(MODEL_DIR; dirs = ("src",), files = ("certify.jl", "check.jl"))
    meta = data["metadata"]
    meta["source_sha256"], meta["core_sha256"] = prov.source_sha256, prov.core_sha256
    meta["provenance_refresh"] = Dict{String,Any}("script" => SCRIPT, "from_revision" => sha,
        "utc" => string(now(UTC)), "scope" => "only source_sha256 and core_sha256 were " *
        "rewritten; every other value, including the original run record, equals from_revision")
    return data
end

function refresh(rev)
    sha = strip(read(Cmd(`git rev-parse $rev`; dir = REPO), String))
    for name in certificates()
        data = refresh!(ordered_at_revision(rev, name), rev, sha)
        write_result(joinpath(RESULTS_DIR, name), data)
    end
    write_result(joinpath(RESULTS_DIR, "suite.json"),
        refresh!(ordered_at_revision(rev, "suite.json"), rev, sha); compact = true)
    println("refreshed the provenance of ", length(certificates()) + 1, " files from $rev ($sha)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    args = filter(!=("--verify"), ARGS)
    length(args) == 1 || error("usage: refresh_provenance.jl [--verify] REV")
    "--verify" in ARGS || refresh(only(args))
    verify(only(args))
end
