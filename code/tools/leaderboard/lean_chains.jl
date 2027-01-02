# Generate the Lean chain certificates of the seeded leaderboard records:
#
#     julia --project=tools/leaderboard tools/leaderboard/lean_chains.jl
#
# For every row of home_page/_data/records.yml whose Lean theorem `Leaderboard.Records.<M>.<x>`
# is listed in CHAINED below, this reads the exact seed defects (εₛ, εₜ) from the row's
# certificate (or `lean.certificate`) with the validator's own reader, computes a chain with
# lean/scripts/chain_certificate.jl, and writes it as `Leaderboard.Chains.<M>.<x>` to
# leaderboard/Leaderboard/Chains/<M>.lean, where `decide +kernel` re-checks every inequality.
# It also writes the theorem's `r` and the decimal of log r / β₀ (rounded down, at the
# precision of the row's headline decimal) into the row's `lean:` line. This script only
# searches; Lean and the validator check everything it writes.
#
# The chain has J = 14 doublings and 8 significant digits. The Lean tail condition costs about
# 2⁻ᴶ log 5 / β₀ against the computer bound, which follows the recurrence to J = 48 in
# logarithms; at J = 14 the two agree to about 10⁻⁵ relative.

using LeaderboardCheck
using LeaderboardCheck:
    certificate_candidates,
    load_certificate,
    match_certificate,
    cert_exact,
    log_enclosure,
    params_agree,
    window_defects
using YAML

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(ROOT, "code", "lean", "scripts", "chain_certificate.jl"))

const J = 14
const DIGITS = 8

# Records whose seed is proved in Lean rather than read from a certificate: the defects of the
# kernel-checked seed theorems.
const KERNEL_SEEDS = Dict(
    "Leaderboard.Records.IsingLongitudinal.g_1_4_h_1_20" =>
        (big(9064) // 10^9, big(3141) // 10^8),
)

const HEADER = """
/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
import CertifiedGaps.ChainCheck
"""

"""
    lean_seed(rec, name)

The exact seed `(n₀, β₀, εₛ, εₜ)` of a row's Lean theorem (`window_defects` when the seed entry
states no defects): the row's seed in its certificate, or,
when the row names `lean.certificate`, the seed of that certificate at `β₀ = lean.beta` (which
must have a single seed length).
"""
function lean_seed(rec, name)
    seed = rec["seed"]
    n0, β0 = parse_exact(string(seed["n0"])), parse_exact(string(seed["beta0"]))
    haskey(KERNEL_SEEDS, name) && return (n0, β0, KERNEL_SEEDS[name]...)
    params = something(get(rec, "params", nothing), Dict())
    path = get(rec["lean"], "certificate", rec["certificate"])
    if haskey(rec["lean"], "certificate")
        β0 = parse_exact(rec["lean"]["beta"])
        data = load_certificate(joinpath(ROOT, path))
        lengths = unique(
            cert_exact(c.n0) for c in certificate_candidates(data) if
            cert_exact(c.beta) == β0 && params_agree(c.scope, params)
        )
        length(lengths) == 1 || error("$(rec["id"]): $path has seed lengths $lengths at β₀ = $β0")
        n0 = lengths[1]
    end
    c = match_certificate(joinpath(ROOT, path), n0, β0, params)
    if c !== nothing && c.s !== nothing && c.t !== nothing
        return (n0, β0, cert_exact(c.s), cert_exact(c.t))
    end
    w = window_defects(joinpath(ROOT, path), n0, β0, params)
    w === nothing && error("$(rec["id"]): $path states no exact defects for the seed ($n0, $β0)")
    return (n0, β0, w...)
end

"The decimal of log r / β rounded down at `k` places, or `nothing` if the enclosure straddles."
function floor_decimal(r, β, k)
    lo, hi = log_enclosure(r)
    lo, hi = lo / β, hi / β
    q = floor(BigInt, lo * big(10)^k) // big(10)^k
    q + big(1) // big(10)^k > hi || return nothing
    s = string(numerator(q * big(10)^k))
    s = lpad(s, k + 1, '0')
    return s[1:(end-k)] * "." * s[(end-k+1):end]
end

function lean_chain(εs, εt)
    c = chain(εs, εt, J, DIGITS)
    c === nothing && error("the recurrence leaves z < 1 within $J steps")
    s, t = c
    ε = max(s[end], t[end])
    ε <= 1 // 100 || error("defects at scale $J are $(Float64(ε)) > 1/100")
    r = best_r(s, t, ε, DIGITS)
    r === nothing && error("no r > 1 satisfies the rate conditions")
    return s, t, r, ε
end

function rational_string(q)
    return denominator(q) == 1 ? string(numerator(q)) : string(numerator(q), "/", denominator(q))
end

function main()
    yaml_path = joinpath(ROOT, "home_page", "_data", "records.yml")
    data = YAML.load_file(yaml_path)
    text = read(yaml_path, String)
    modules = Dict{String,Vector{String}}()
    for rec in data["records"]
        leanrow = get(rec, "lean", nothing)
        leanrow === nothing && continue
        name = leanrow["name"]
        parts = split(name, '.')
        mod, thm = parts[3], parts[4]
        n0, β0, εs, εt = lean_seed(rec, name)
        s, t, r, ε = lean_chain(εs, εt)
        k = max(length(split(rec["bound"]["decimal"], '.')[2]), 6)
        dec = something(floor_decimal(r, β0, k), floor_decimal(r, β0, k - 1))
        src =
            haskey(KERNEL_SEEDS, name) ? "the kernel-checked seed of `SeedKernel.Ising.Seed`" :
            "`" * get(leanrow, "certificate", rec["certificate"]) * "`"
        block = """
            /-- `$(rec["id"])`: seed `(n₀, β₀) = ($(numerator(n0)), $(rational_string(β0)))` from
            $src; `log r / β₀ ≥ $dec`. -/
            def $thm : ChainCertificate where
            $(lean_list("s", s, DIGITS))
            $(lean_list("t", t, DIGITS))
              r := $(lean(r, DIGITS))
              ε := $(lean(ε, DIGITS))

            theorem $(thm)_valid : $thm.Valid := by decide +kernel
            """
        push!(get!(modules, mod, String[]), block)
        # The row's `lean:` line: replace r and decimal, keep everything else.
        line = match(Regex("lean: \\{name: " * replace(name, "." => "\\.") * ",[^\\n]*"), text)
        line === nothing && error("$(rec["id"]): no single-line `lean:` entry for $name")
        new = replace(
            line.match,
            r"r: \"[^\"]*\"" => "r: \"$(rational_string(r))\"",
            r"decimal: \"[^\"]*\"" => "decimal: \"$dec\"",
        )
        text = replace(text, line.match => new)
        println(
            rpad(rec["id"], 32),
            " r = ",
            rational_string(r),
            "  log r / β₀ ≥ ",
            dec,
            "  (row: ",
            rec["bound"]["decimal"],
            ")",
        )
    end
    write(yaml_path, text)
    dir = joinpath(ROOT, "code", "leaderboard", "Leaderboard", "Chains")
    mkpath(dir)
    for (mod, blocks) in sort(collect(modules))
        open(joinpath(dir, mod * ".lean"), "w") do io
            print(io, HEADER, "\n")
            print(
                io,
                """
          /-!
          # Chain certificates: `Leaderboard.Records.$mod`

          Generated by `tools/leaderboard/lean_chains.jl` from the seed defects of the
          certificates named below; do not edit. Each `x` is the chain of the record
          `Leaderboard.Records.$mod.x`, and `x_valid` checks it in the kernel.
          -/

          namespace Leaderboard.Chains.$mod

          open CertifiedGaps

          """,
            )
            print(io, join(blocks, "\n"))
            print(io, "\nend Leaderboard.Chains.$mod\n")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
