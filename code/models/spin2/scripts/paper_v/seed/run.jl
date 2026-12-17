# From the repository root with OPENBLAS_NUM_THREADS=1, use
# julia --project=code/julia code/models/spin2/scripts/paper_v/seed/run.jl ROOT STAGE
# ROOT is the extracted Spin2Proof directory. STAGE = seed, quintets, small_twists, or tight.
# This driver only reads trial JSON. The seed stage builds its own blocks in Julia.
# Use round-to-nearest IEEE binary64 with gradual underflow and standard BLAS dot
# products, without fast-math reassociation. The optional tight stage adds lengths 2–7.
module FiniteSpectra

using JSON3, LinearAlgebra, SparseArrays
using KrylovKit: eigsolve
using Random: Xoshiro
using CertifiedGaps.VerifiedSpectra: verified_eigen

const Exact = Rational{BigInt}
function machin(terms)
    atan_inv(a) = sum((-1)^j // ((2j + 1) * big(a)^(2j + 1)) for j in 0:(terms-1))
    return 16atan_inv(5) - 4atan_inv(239)
end

include("caps.jl")
include("charged.jl")
include("blocks.jl")
include("spectrum.jl")

"""Run one stage of the supplied Spin2Proof verification with Julia binary64 arithmetic."""
function main(args)
    length(args) == 2 || error("expected ROOT and seed, quintets, small_twists or tight")
    root, stage = args
    isdir(joinpath(root, stage == "tight" ? "seed" : stage)) ||
        error("Missing stage directory: $root/$stage")
    @assert Base.Rounding.rounding(Float64) == RoundNearest
    @assert !Base.get_zero_subnormals()
    BLAS.set_num_threads(1)
    if stage == "seed"
        bound = direct(moments(8))
        println("F(16,3) upper, units of 10^-8: ", ceil(BigInt, 10^8 * bound))
    elseif stage == "tight"
        tighter()
    elseif stage == "quintets" || stage == "small_twists"
        check_charged(joinpath(root, stage), stage == "small_twists")
    else
        error("unknown stage $stage")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
end
