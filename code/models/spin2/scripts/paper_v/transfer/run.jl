# julia --project=code/julia code/models/spin2/scripts/paper_v/transfer/run.jl \
#   /path/to/Spin2Proof spatial [5 7 10 15 22 32]
#   /path/to/Spin2Proof long [OUTPUT_DIRECTORY [0 1 ... 12]]
# Input JSON and native kernels remain in the supplement. No edits to that tree.
module Transfer
using JSON3, LinearAlgebra, SparseArrays, SHA, Libdl, KrylovKit

const Q = Rational{BigInt}
parity(j) = isodd(j) ? -1 : 1
spins(i, j) = abs(i-j):(i+j)
readtrial(dir, name) = JSON3.read(read(joinpath(dir, "$name.json"), String))
const quad = Sys.ARCH == :aarch64 && Sys.isapple()

# Both upstream kernels require at least 64 bits of significand. Apple arm64
# long double has only 53, so request GCC binary128 there, including literals.
function withkernel(f, dir, spatial)
    src = read(joinpath(dir, spatial ? "check.cpp" : "kern.cpp"), String)
    digest =
        spatial ? "d77a1c3402ce87ee47af1012bb97dc7e045a7c7f04a5dbfd3058efd9649306c8" :
        "4545721cde5221e50cc9e3a26a9e33e8add0cff4cba968196c40ba3fcce7534a"
    @assert bytes2hex(sha256(src)) == digest
    mktempdir() do tmp
        obj = joinpath(tmp, "kernel.so")
        source = joinpath(tmp, "kernel.cpp")
        compiler = get(ENV, "CXX", quad ? "g++-16" : "g++")
        opts = String[]
        if quad
            src = replace(
                src,
                "long double"=>"__float128",
                r"std::numeric_limits<(ld|L)>::digits"=>"__FLT128_MANT_DIG__",
                r"([0-9])L"=>s"\1Q",
                "std::isfinite("=>"__builtin_isfinite(",
            )
            if !spatial
                src =
                    "#include <quadmath.h>\n" *
                    replace(src, "abs("=>"__builtin_fabsf128(", "sqrtl("=>"sqrtq(")
                push!(opts, "-lquadmath")
            end
        elseif Sys.ARCH != :x86_64
            error("Requires x86-64 extended or Apple arm64 GCC binary128")
        end
        if !spatial
            # The Julia side packs padded x87 or IEEE binary128 values explicitly.
            bits = quad ? 113 : 64
            mant = quad ? "__FLT128_MANT_DIG__" : "std::numeric_limits<L>::digits"
            src *= "\nstatic_assert(sizeof(L)==16 && $mant==$bits);\n"
        end
        write(source, src)
        flags = `-std=gnu++17 -O3 -march=native -ffp-contract=off -fno-fast-math`
        run(`$compiler $flags -shared -fPIC $source -o $obj $opts`)
        Libdl.dlopen(obj) do lib
            @assert ccall(dlsym(lib, spatial ? :checkmode : :check), Cint, ()) == 1
            f(lib)
        end
    end
end

include("spatial.jl")
include("schur.jl")
include("angular.jl")
include("long.jl")

"""Replay the spectral part of one stage in the Spin2Proof supplement."""
function main(args)
    root, stage, more... = args
    dir = joinpath(root, stage)
    @assert stage in ("spatial", "long")
    BLAS.set_num_threads(1)
    @assert !get_zero_subnormals()
    setprecision(BigFloat, 256) do
        withkernel(dir, stage=="spatial") do lib
            if stage=="spatial"
                spatialstage(
                    lib,
                    dir,
                    isempty(more) ? [5, 7, 10, 15, 22, 32] : parse.(Int, more),
                )
            else
                out = isempty(more) ? mktempdir(cleanup = false) : first(more)
                sectors = length(more)<2 ? collect(0:12) : parse.(Int, more[2:end])
                longstage(lib, dir, out, sectors)
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
end
