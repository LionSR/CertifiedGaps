# Certified computation: rigorous enclosures of the energy and the energy variance of a ring
# matrix-product state for the perturbed spin-1 ring
#
#     H^λ_N = Σ_j ( X_{j,j+1} − λ X_{j,j+1}² ),   X = S·S,   λ = 1/M  (M a positive integer),
#
# used for the upper bound on the ground-state expectation of Σ_j X² in the Heisenberg ring
# (Lean: `RigorousRG/SpinOneBiquadratic.lean`). The computation is that of umps_moments_arb.jl
# (same reader, blocks, powers and outward rounding) applied to the integer bond matrix
# M X − X² = M H^λ-bond; energies are divided by M and variances by M² in exact rational
# arithmetic before the decimal rounding.
#
# Trusted base: FLINT/Arb, GMP, Julia BigInt/Rational, this script and umps_moments_arb.jl.
#
# Usage: NEMO_THREADED=1 julia -t 4 --project=code/julia \
#          code/rigorous-rg/scripts/biquadratic_moments_arb.jl M FILE.json OUT.json N [N ...]
include(joinpath(@__DIR__, "umps_moments_arb.jl"))

const HEISENBERG_BOND = bond_matrix()
const MSCALE = Ref(big(1))

# The included script builds every operator from `bond_matrix()`; redefining it switches the
# whole computation to the integer bond M X − X².
bond_matrix() = MSCALE[] .* HEISENBERG_BOND .- HEISENBERG_BOND * HEISENBERG_BOND

function main_biquadratic(args)
    M = parse(BigInt, args[1])
    M > 0 || error("M must be positive")
    MSCALE[] = M
    path, outpath = args[2], args[3]
    Ns = parse.(Int, args[4:end])
    A, q2, info = read_state_exact(path)
    # shift per bond near the expected value of M X − X² (only affects cancellation)
    res = ring_enclosures(A, q2, Ns; prec=160, e0=Float64(M) * (-1.4014840) - 2.44)
    rows = Dict{String,Any}()
    for N in Ns
        r = res[N]
        elo, ehi = endpoints(r.energy)
        vlo, vhi = endpoints(r.variance)
        d = 10
        row = Dict("e_lo" => dec_string(dec_floor(elo / M, d), d),
            "e_hi" => dec_string(dec_ceil(ehi / M, d), d),
            "V" => dec_string(dec_ceil(vhi / M^2, 14), 14),
            "variance_lower" => dec_string(dec_floor(vlo / M^2, 14), 14),
            "scaled_energy_ball" => string(r.energy), "scaled_variance_ball" => string(r.variance))
        rows[string(N)] = row
        println("N = $N: E ∈ [", row["e_lo"], ", ", row["e_hi"], "], V ≤ ", row["V"],
            " (≥ ", row["variance_lower"], ")")
    end
    meta = Dict("lambda" => "1//$M", "tensor_file" => basename(path),
        "tensor_file_sha256" => info.file_sha256, "tensor_bits_sha256" => info.tensor_bits_sha256,
        "precision_bits" => 160, "script_sha256" => bytes2hex(sha256(read(@__FILE__))),
        "helpers_sha256" => bytes2hex(sha256(read(joinpath(@__DIR__, "umps_moments_arb.jl")))),
        "julia_version" => string(VERSION),
        "definition" => "energy and variance of H^lambda = sum_j (X - lambda X^2), X = S.S, in " *
                        "the ring state Tr(A_{s1}...A_{sN}); decimals rounded outward",
        "lengths" => rows)
    open(io -> JSON3.pretty(io, meta), outpath, "w")
    println("wrote ", outpath)
end

main_biquadratic(ARGS)
