"""
    DimerizedLiftedSeed

Gap certificates for the dimerized spin-1/2 Heisenberg chain with the bonds 1 + δ (inside a
cell) and 1 − δ (between cells), L cells on a ring, from twisted traces on rings of at most 12
cells. The method is that of `code/models/blbq_lifted_seed`. The steps are

1. `TwistedRings`: enclosed levels of the twisted rings (complete for n ≤ 8, the lowest ones for
   n = 10, 12);
2. `TraceTable`: two-sided trace bounds that cover the missed levels by reflection positivity;
3. `TrialEnergy`: a matrix-product state on 4k cells with energy below −4kκ;
4. `LiftedSeed`: the two seed defects in exact rationals (the conditions of the Lean
   `LiftedSeed.Valid`), and the core `certified_gap_bound`.
"""
module DimerizedLiftedSeed

using IntervalArithmetic, KrylovKit, LinearAlgebra
using CertifiedGaps: certified_gap_bound
using CertifiedGaps.ExactArithmetic: parse_rational
using CertifiedGaps.GapCertificates: _chain
using CertifiedGaps.Recurrence: rational_gap_chain, to_interval
using CertifiedGaps.Results

include("TwistedRings.jl")
include("TraceTable.jl")
include("TrialEnergy.jl")
include("LiftedSeed.jl")
using .TwistedRings, .TraceTable, .TrialEnergy, .LiftedSeed

const MODEL = dirname(@__DIR__)
const RESULTS = joinpath(MODEL, "results")

"Complete rings, recomputed by every check."
const FULL_RINGS = (4, 6)
"Complete rings whose enclosed spectra are stored (recomputed by `check.jl --full`)."
const STORED_FULL = (8,)
"Number of enclosed levels per block with S^z = 0, 1, 2, … on the larger rings."
const LEVEL_COUNTS = (10 => (24, 24, 18, 12, 8), 12 => (12, 12, 8, 4))
const PARTIAL_RINGS = first.(LEVEL_COUNTS)

counts(n) = last(only(filter(p -> first(p) == n, LEVEL_COUNTS)))

"The Float64 couplings of the chain with dimerization δ."
couplings(δ) = Couplings(dimer_cell(δ))

"Compute the enclosed levels of the ring of n cells with twist column g (all of them for
`STORED_FULL`, the lowest ones of each block otherwise)."
function compute_levels(J, n, g; progress = true)
    n in STORED_FULL && return full_levels(n, couplings(J), g)
    c = counts(n)
    return partial_levels(n, couplings(J), g; howmany = M -> c[M+1], Mmax = length(c) - 1,
        progress)
end

level_path(id, n, g; dir = RESULTS) = joinpath(dir, "levels_$(id)_n$(n)_g$(g).json.gz")
const LEVEL_FORMAT = "enclosed low levels of one twisted ring v1"

"Store enclosed levels losslessly (shortest round-trip decimals and exact rational radii)."
function write_levels(path, J, n, g, levels)
    data = Dict("format" => LEVEL_FORMAT, "coupling" => string(J), "n" => n, "twist" => g,
        "complete" => n in STORED_FULL,
        "blocks" => [Dict("Sz" => l.M, "momentum" => l.m, "multiplicity" => l.multiplicity,
            "radius" => string(l.radius), "centers" => string.(l.center)) for l in levels])
    write_result(path, data; compact = true)
    back = read_levels(path, J, n, g)
    all(a.center == b.center && a.radius == b.radius for (a, b) in zip(back, levels)) ||
        error("$path does not read back as the levels written")
    return path
end

"""
Read stored levels. The blocks must be distinct members of `block_list` with its multiplicities,
so that no eigenvalue of the ring is counted twice.
"""
function read_levels(path, J, n, g)
    data = read_result(path; exact = false)
    data["format"] == LEVEL_FORMAT && parse_rational(data["coupling"]) == J && data["n"] == n &&
        data["twist"] == g && get(data, "complete", false) == (n in STORED_FULL) ||
        error("$path does not hold the levels of n = $n, g = $g")
    complete = n in STORED_FULL
    allowed = Dict((M, m) => mult for (M, m, mult) in block_list(n, g))
    out = Levels[]
    for b in data["blocks"]
        key = (Int(b["Sz"]), Int(b["momentum"]))
        pop!(allowed, key, 0) == b["multiplicity"] || error("$path: bad or repeated block $key")
        radius = parse_rational(b["radius"])
        radius >= 0 || error("$path: negative radius")
        push!(out, Levels(parse.(Float64, b["centers"]), radius, Int(b["multiplicity"]), key...,
            complete))
    end
    !complete || sum(l.multiplicity * length(l.center) for l in out) == big(4)^n ||
        error("$path: the blocks do not add up to 4^$n states")
    return out
end

# ---------------------------------------------------------------------- reflection positivity
"""
    verify_rp(δ) -> NamedTuple

Exact proof that the dimerized chain is a reflection-positive ring with one strong bond per cell.
With the real matrices X = S^x, A = iS^y, Z = S^z of one spin 1/2, S·S = X⊗X − A⊗A + Z⊗Z. In the
frame U = 1 ⊗ 2A (the rotation exp(iπS^y) of the right spin of every cell), the weak bond between
the right spin of one cell and the left spin of the next is h = −(1 − δ) Σ_P (1⊗P) ⊗ (P⊗1), the
cell term is o = U ((1 + δ) S·S) Uᵀ, and with the swap F of the two spins of a cell

    −h = (1 − δ) Σ_C C ⊗ F C F,   C ∈ {1⊗X, 1⊗A, 1⊗Z},   F o F = o,   o = oᵀ real.

This is the frame of `code/models/dimerized_heisenberg`. All identities are checked over ℚ,
together with the fact that the two-cell term of `dimer_cell(δ)`, whose spectra are enclosed, is
the physical weak bond plus half of the physical cell term on either cell.
"""
function verify_rp(δ::Rational)
    0 <= δ < 1 || error("the weak bond needs a positive coupling: 0 ≤ δ < 1")
    X, A, Z = Q[0 1//2; 1//2 0], Q[0 1//2; -1//2 0], Q[1//2 0; 0 -1//2]
    one2, one4 = Matrix{Q}(I, 2, 2), Matrix{Q}(I, 4, 4)
    SS = kron(X, X) - kron(A, A) + kron(Z, Z)
    SS == exchange() || error("the exchange matrix differs from X⊗X − A⊗A + Z⊗Z")
    F = Q[1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1]
    F == transpose(F) && F * F == one4 || error("F is not a symmetric involution")
    all(F * kron(a, b) * F == kron(b, a) for a in (X, A, Z), b in (X, A, Z)) ||
        error("F is not the swap")
    factors = [kron(one2, c) for c in (X, A, Z)]
    weak = (1 - Q(δ)) * kron(one2, SS, one2)                 # physical bond, right ⊗ left spin
    U = kron(one2, 2A)
    U * transpose(U) == one4 || error("the frame change is not orthogonal")
    h = kron(U, U) * weak * transpose(kron(U, U))
    -h == (1 - Q(δ)) * sum(kron(C, F * C * F) for C in factors) ||
        error("the reflected form fails")
    strong = (1 + Q(δ)) * SS
    o = U * strong * transpose(U)
    o == transpose(o) && F * o * F == o || error("the cell term is not symmetric under F")
    dimer_cell(δ).bond == weak + (kron(strong, one4) + kron(one4, strong)) / 2 ||
        error("the cell of the spectra is not the physical chain")
    return (; cell = o)
end

# -------------------------------------------------------------------------------- the points
"""
One certified point: the dimerization δ, the energy shift κ per cell, the inverse temperature β₀
of the table, the inverse temperatures β′ of the tail bounds (for 10, 12 cells; their number sets
the longest ring of the point), and the seed data (q, r, j, l) of `LiftedSeed`: n₀ = 2qr and
β = (l/j)β₀.
"""
struct Point
    coupling::Rational{Int}
    κ::Q
    β₀::Q
    tails::Vector{Q}
    q::Int
    r::Int
    j::Int
    l::Int
end
n₀(p::Point) = 2 * p.q * p.r
β(p::Point) = p.β₀ * p.l // p.j
trial_length(p::Point) = 2 * n₀(p)
partial_rings(p::Point) = PARTIAL_RINGS[1:length(p.tails)]

include("points.jl")

certificate_path(id; dir = RESULTS) = joinpath(dir, "certificate_$id.json")
trial_path(id; dir = RESULTS) = joinpath(dir, "trial_$id.json")

"The rings 4, 6 (recomputed), 8 (stored) and 10, 12 with their tail bounds, and the tail records."
function rings(p::Point, partial)
    c = couplings(p.coupling)
    data = [RingData(n, ntuple(g -> full_levels(n, c, g), 3)) for n in FULL_RINGS]
    append!(data, [RingData(n, partial(n)) for n in STORED_FULL])
    records = map(zip(partial_rings(p), p.tails)) do (n, β′)
        ring = RingData(n, partial(n))
        tail = set_tail!(ring, data, β′, p.κ)
        push!(data, ring)
        Dict("n" => n, "beta" => string(β′), "caps" => collect(string.(tail.caps)),
            "missed_weight" => collect(string.(tail.D)))
    end
    return data, records
end

const TABLE_MARGIN = Q(1, big(10)^7)
const TABLE_DIGITS = 9
"Trace bounds at β₀ widened by `TABLE_MARGIN`, so that a replay on another platform fits inside."
function trace_table(data, p::Point; margin = TABLE_MARGIN)
    return Dict(r.n => map(trace_bounds(r, p.β₀, p.κ)) do (lo, hi)
        (round_down_to(lo - margin, TABLE_DIGITS), round_up_to(hi + margin, TABLE_DIGITS))
    end for r in data)
end
sector_table(traces) = Dict(n => sector_bounds(z) for (n, z) in traces)

function read_trial(id; dir = RESULTS)
    data = read_exact_json(trial_path(id; dir))
    data["bits"] == string(TENSOR_BITS) || error("unexpected tensor scale")
    return tensor_from_integers(parse.(BigInt, data["entries"]), parse(Int, data["chi"]), 4)
end

"Check that the trial state proves E₀(4k) < −4kκ; returns the exact upper bound on the energy."
function verify_trial(id, p::Point; dir = RESULTS)
    L = trial_length(p)
    e = energy_upper(read_trial(id; dir), couplings(p.coupling), L)
    e < -L * p.κ || error("the trial energy does not lie below −$(L)κ")
    return e
end

encode_bounds(t) = Dict(string(n) => [[string(lo), string(hi)] for (lo, hi) in z] for (n, z) in t)
decode_bounds(d) = Dict(parse(Int, string(n)) =>
    ntuple(g -> (parse_rational(z[g][1]), parse_rational(z[g][2])), 3) for (n, z) in d)

encode_seed(S) = Dict("q" => S.q, "r" => S.r, "j" => S.j, "l" => S.l,
    "filters" => [Dict("a" => f.a, "polynomial" => string.(f.q)) for f in S.filters],
    "caps" => collect(string.(S.cap)), "masses" => collect(string.(S.mass)),
    "D" => string(S.D), "E" => string(S.E), "tau" => string(S.τ), "tau0" => string(S.τ₀),
    "t0" => string(S.t0), "steps" => string.(S.steps), "Rq" => string(S.Rq))
int(x) = parse(Int, string(x))
function decode_seed(d, εs, εt)
    three(key) = ntuple(s -> parse_rational(d[key][s]), 3)
    number(key) = parse_rational(d[key])
    filters = ntuple(3) do s
        f = d["filters"][s]
        (; a = int(f["a"]), q = Q[parse_rational(x) for x in f["polynomial"]])
    end
    return (; filters, cap = three("caps"), mass = three("masses"), q = int(d["q"]),
        r = int(d["r"]), j = int(d["j"]), l = int(d["l"]), D = number("D"), E = number("E"),
        τ = number("tau"), τ₀ = number("tau0"), t0 = number("t0"),
        steps = Q[parse_rational(x) for x in d["steps"]], Rq = number("Rq"), εs, εt)
end

"""
    certify(id; dir = RESULTS)

Write the certificate of `POINTS[id]` from the stored trial tensor and the stored levels;
levels that are not stored yet are computed first (minutes; `julia -t 2` uses two cores).
"""
function certify(id; dir = RESULTS)
    p = POINTS[id]
    rp = verify_rp(p.coupling)
    energy = verify_trial(id, p; dir)
    data, tails = rings(p, n -> ntuple(3) do g
        path = level_path(id, n, g; dir)
        isfile(path) || write_levels(path, p.coupling, n, g, compute_levels(p.coupling, n, g))
        read_levels(path, p.coupling, n, g)
    end)
    traces = trace_table(data, p)
    table = sector_table(traces)
    S = build_seed(table, propose_filters(table); p.q, p.r, p.j, p.l)
    failed = check_seed(table, S)
    isempty(failed) || error("the seed conditions fail: $(join(failed, ", "))")
    bound = certified_gap_bound(S.εs, S.εt, β(p)).bound
    bound === nothing && error("the seed is not admissible")
    chain = _chain(S.εs, S.εt, n₀(p), β(p))
    names = [basename(level_path(id, n, g)) for n in (STORED_FULL..., partial_rings(p)...)
             for g in 1:3]
    inputs = [names; basename(trial_path(id))]
    cert = Dict{String,Any}(
        "format" => "CertifiedGaps ring gap certificate v1 (lifted seed, partial spectra)",
        "model" => Dict("name" => "dimerized spin-1/2 Heisenberg chain",
            "hamiltonian" => "H_L = (1 + delta) sum_j S_{2j-1}.S_{2j} + " *
                "(1 - delta) sum_j S_{2j}.S_{2j+1}",
            "cell" => "one strong bond (two spins); lengths count cells",
            "delta" => string(p.coupling)),
        "params" => Dict("delta" => string(p.coupling)),
        "rp" => Dict("identity" => "-h = (1 - delta) sum_C C x F C F, C in 1x{X,A,Z}, " *
                "F = swap, o = U ((1 + delta) S1.S2) U^T, U = 1 x exp(i pi S^y)",
            "cell_term" => [string.(row) for row in eachrow(rp.cell)]),
        "shift" => string(p.κ), "table_beta" => string(p.β₀),
        "traces" => encode_bounds(traces), "tails" => tails,
        "trial" => Dict("length" => trial_length(p),
            "energy_upper" => string(round_up_to(energy, 12))),
        "lifted_seed" => encode_seed(S),
        "seed" => Dict("n0" => n₀(p), "beta0" => string(β(p)), "eps_s" => string(S.εs),
            "eps_t" => string(S.εt)),
        "chain" => chain, "gap_lower_bound" => chain["gap_strict_lower"],
        "interval_bound_decimal" => bound,
        "lengths" => Dict("L0" => n₀(p), "parity" => "even", "boundary" => "periodic"),
        "input_sha256" => Dict(f => sha256_file(joinpath(dir, f)) for f in inputs),
        "metadata" => model_metadata(MODEL, "point $id";
            packages = (IntervalArithmetic, KrylovKit), certified = true))
    write_result(certificate_path(id; dir), cert)
    println("$id: n0 = $(n₀(p)), beta = $(β(p)), eps_s = $(Float64(S.εs)), ",
        "eps_t = $(Float64(S.εt)), gap >= $bound (chain $(chain["gap_strict_lower"]))")
    return cert
end

"""
    check(id; full = false, dir = RESULTS)

Verify the stored certificate of `POINTS[id]`. The trace table is rebuilt from the stored levels
or, with `full`, from levels computed afresh on all rings, and must lie inside the stored table;
every seed condition is then checked exactly on the stored data.
"""
function check(id; full = false, dir = RESULTS)
    p = POINTS[id]
    cert = read_exact_json(certificate_path(id; dir))
    files = verify_model_metadata(cert["metadata"], MODEL)
    for (f, digest) in cert["input_sha256"]
        sha256_file(joinpath(dir, String(f))) == digest || error("$f differs from its stored hash")
    end
    parse_rational(cert["params"]["delta"]) == p.coupling && parse_rational(cert["shift"]) == p.κ &&
        parse_rational(cert["table_beta"]) == p.β₀ || error("the stored parameters differ")
    verify_rp(p.coupling)
    verify_trial(id, p; dir)
    data, _ = rings(p, n -> ntuple(3) do g
        full ? compute_levels(p.coupling, n, g) :
        read_levels(level_path(id, n, g; dir), p.coupling, n, g)
    end)
    traces = decode_bounds(cert["traces"])
    for (n, z) in trace_table(data, p; margin = Q(0)), g in 1:3
        traces[n][g][1] <= z[g][1] <= z[g][2] <= traces[n][g][2] ||
            error("the trace of n = $n, g = $g leaves the stored interval")
    end
    seed = cert["seed"]
    S = decode_seed(cert["lifted_seed"], parse_rational(seed["eps_s"]),
        parse_rational(seed["eps_t"]))
    (S.q, S.r, S.j, S.l) == (p.q, p.r, p.j, p.l) && int(seed["n0"]) == n₀(p) &&
        parse_rational(seed["beta0"]) == β(p) || error("the stored seed differs from the point")
    failed = check_seed(sector_table(traces), S)
    isempty(failed) || error("the seed conditions fail: $(join(failed, ", "))")
    chain = rational_gap_chain(S.εs, S.εt, n₀(p), β(p);
        steps = length(cert["chain"]["finite_intervals"]))
    chain["gap_strict_lower"] == cert["gap_lower_bound"] || error("the chain bound differs")
    bound = certified_gap_bound(S.εs, S.εt, β(p)).bound
    # Interval arithmetic may round its last digits differently on another platform.
    stored = parse(Float64, string(cert["interval_bound_decimal"]))
    bound !== nothing && isapprox(bound, stored; atol = 1e-12) ||
        error("the interval bound does not reproduce")
    println("$id: ok ($files sources); even L >= $(n₀(p)), gap >= $bound",
        full ? ", spectra recomputed" : "")
    return bound
end

end
