# The length-eight blocks can be built from their spin configurations.
# No archived matrices or auxiliary trial functions enter this calculation.
include(joinpath(Spatial.HalfChain.SPIN2, "scripts", "paper_v", "seed", "run.jl"))

const SEED_FORMAT = "spin-2 projected moments v1"
const SEED_GRID = 10^9

function seed_bounds(rows)
    @assert length(rows) == 7
    @assert all(v -> length(v) == 3 && all(t -> length(t) == 2 && t[1] <= t[2], v), rows)
    S = FiniteSpectra
    direct = S.direct(last(rows))
    caps = [S.polynomial_cap(getindex.(rows, j), S.FILTERS[j]) for j in 1:3]
    a, b, x = caps
    tighter = a+2b+6x
    @assert tighter <= 28097//10000
    return (; direct, tighter)
end

function widen(t)
    return (round_down(t[1], SEED_GRID)-1//SEED_GRID, round_up(t[2], SEED_GRID)+1//SEED_GRID)
end

"""Store the projected moment enclosures from the three length-two through eight spectra."""
function save_seed(path, raw = [FiniteSpectra.moments(n) for n in 2:8])
    rows = [widen.(v) for v in raw]
    result = seed_bounds(rows)
    config = Dict("beta" => "3", "shift" => string(SHIFT))
    meta = model_metadata(ROOT, config; dirs = DIRS, files = FILES, packages = (JSON3,))
    code = normpath(joinpath(ROOT, "..", ".."))
    source = joinpath("models", "spin2", "scripts", "paper_v", "seed")
    meta["sibling_sha256"] = source_hashes(code; dirs = (source,))
    for k in ("julia_threads", "blas_threads")
        meta[k] = string(meta[k])
    end
    terms = [[string.(t) for t in v] for v in rows]
    data = Dict("format" => SEED_FORMAT, "metadata" => meta, "moments" => terms,
                "payload_sha256" => bytes2hex(sha256(JSON3.write(terms))),
                "direct" => string(result.direct), "polynomial" => string(result.tighter))
    write_result(path, data)
    return result
end

"""Check both length-16 estimates and optionally replay all three twisted spectra."""
function check_seed(path; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == SEED_FORMAT && meta["certified"] === false
    @assert meta["config"] == Dict("beta" => "3", "shift" => string(SHIFT))
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    terms = data["moments"]
    @assert data["payload_sha256"] == bytes2hex(sha256(JSON3.write(terms)))
    rows = [[Tuple(parse_rational.(t)) for t in v] for v in terms]
    result = seed_bounds(rows)
    @assert result.direct == parse_rational(data["direct"])
    @assert result.tighter == parse_rational(data["polynomial"])
    if full
        for n in 2:8
            observed = FiniteSpectra.moments(n)
            for (bound, actual) in zip(rows[n-1], observed)
                @assert bound[1] <= actual[1] <= actual[2] <= bound[2]
            end
        end
    end
    return result
end
