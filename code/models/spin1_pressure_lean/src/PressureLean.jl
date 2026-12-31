"""
    PressureLean

Data and evidence for the Lean theorems `Leaderboard.Pressure.SpinOne.gap_of_inputs` and
`gap_even_of_inputs`: the finite pressure comparison of `code/models/spin1_all_lengths`
(METHOD.md, Sections 3 to 5) on its grid of 81 lengths and 65 inverse temperatures, as integers
that the Lean kernel checks.

This module (1) takes the inputs of the comparison from `spin1_all_lengths` (the bounds at
`t₀ = 29/2`, the trial energies, the rates and the moves), (2) rebuilds the table of bounds
`A(n, t)` in decimals with witnesses for every power (`design`), (3) checks every integer
condition with `Rules`, the exact mirror of the Lean definitions, (4) writes the Lean data file,
and (5) compares the hypotheses of the Lean theorem with what `spin1_all_lengths` certifies.
"""
module PressureLean

using CertifiedGaps
using CertifiedGaps.ExactArithmetic: parse_rational
using CertifiedGaps.Results
using SHA: sha256

const MODEL = dirname(@__DIR__)
const RESULTS = joinpath(MODEL, "results")
const REPO = normpath(joinpath(MODEL, "..", "..", ".."))
const LEAN_DIR = joinpath(REPO, "code", "leaderboard", "Leaderboard")
const LEAN_DATA = joinpath(LEAN_DIR, "PressureSpinOneData.lean")
const LEAN_THEOREM = joinpath(LEAN_DIR, "SpinOnePressure.lean")
const CERTIFICATE = joinpath(RESULTS, "certificate.json")
const Q = Rational{BigInt}

# The comparison, its inputs and its certificate are those of `spin1_all_lengths`.
include(joinpath(MODEL, "..", "spin1_all_lengths", "src", "SpinOneExcitations.jl"))
const Upstream = SpinOneExcitations

include("Rules.jl")
using .Rules

# ---------------------------------------------------------------------------------- parameters
"Significant decimal digits of the bounds `A(n, t)` (rounded up) and of the rates."
const TABLE_DIGITS = 30
const RATE_DIGITS = 22
"Trial energies are rounded up to multiples of `1 / ENERGY_SCALE`."
const ENERGY_SCALE = big(10)^25
"Relative inflation of each computed power before rounding, and slack of the log witnesses."
const INFLATION = big(10)^15
const WITNESS_SLACK = big(10)^5
"The seed `(n₀, β₀) = (8200, 1685)` and the exponent of its defects `10⁻²⁵⁷`, `2 · 10⁻²⁵⁷`."
const SEED = (n = 8200, beta = 1685, k = 257)
"The gap `7/20` of the interpolation below the seed length."
const CLAIM = (7, 20)
"The chain from the seed: number of doublings and digits of its entries."
const CHAIN_STEPS = 6
const CHAIN_DIGITS = 8
"`e^{RATE_K · RATE_P / RATE_Q} = e^{1685 · 7/20}` is compared with the rate of the chain."
const RATE_P, RATE_Q, RATE_K = 2359, 64, 16
"The decimal bound of the chain and the same comparison for `e^{1685 · 0.350209}`."
const CHAIN_CLAIM = (350209, 1000000)
const CHAIN_RATE_P, CHAIN_RATE_Q, CHAIN_RATE_K = 118020433, 12800000, 64

include("Design.jl")
include("LeanData.jl")
include("Certificate.jl")

end
