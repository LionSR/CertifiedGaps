# julia --project=code/julia code/models/spin2/scripts/paper_v/transfer/test_transfer.jl \
#   /path/to/Spin2Proof [OUTPUT_DIRECTORY]
# The optional directory can contain a subset of the long-stage spectra.
using Test, JSON3
include("run.jl")
const T = Transfer
const root = first(ARGS)

@testset "Angular tensors" begin
    # Integers from independent evaluations with the supplement's coeff.py.
    @test T.tensorproduct(4, 4, 3, 2, 2, 1)*T.dyad == -2638678236364533524
    @test T.channel(3, 3, 4, 4, 2, 4)*T.dyad == -659828190705568051
    @test T.recouple(2, 2, 2, 3, 4, 2)*T.dyad == 3125021072525097795
    @test all(x->T.unpack(T.pack(x))==x, (0.0, 1.0, -0.75, 2.0^-400))
    @test sum((2q+1)*size(T.metadata(q, p), 2) for q in 0:12 for p in (1, -1)) == 686^2
    @test size(T.trial686(joinpath(root, "long"))) == (124, 124)
end

@testset "Spatial seed and packed principal block" begin
    s = T.inputs(T.readtrial(joinpath(root, "spatial"), "seed5"))
    @test s.dim == 90
    @test_throws AssertionError T.tensors([1], 1, [128<<42])
    @test_throws AssertionError T.tensors([1], 1, [1, 2])
    A = T.table(s.sp, 1, 1, -1)
    M = T.matrix(A, A, s.t; q = s.q)
    @test A.n == 308
    @test T.issymmetric(M)
    @test T.eigmax(T.Symmetric(Matrix(M))) ≈ 9.286081094667837
end

if length(ARGS)==2
    @testset "Selected transfer spectra against reference enclosures" begin
        records = filter(endswith(".json"), readdir(ARGS[2]))
        @test !isempty(records)
        for file in records
            x = JSON3.read(read(joinpath(ARGS[2], file), String))
            y = JSON3.read(read(joinpath(root, "long", "spectra", file), String))
            @test x.n == y.n
            @test x.cut < 0.73
            # This regression expects the widest-gap rule to choose the same split.
            xmode = sort(collect(x.modes); by = row->row[1][1])
            ymode = sort(collect(y.modes); by = row->row[1][1])
            @test length(xmode)==length(ymode)
            for (a, b) in zip(xmode, ymode)
                @test length(a)==length(b)==5
                @test all(abs(c-d)<=r+s for ((c, r), (d, s)) in zip(a, b))
            end
        end
    end
end

# Optional native check exercises both partial-eigensystem verification paths
# without constructing the large Schur problems of the full spatial replay.
if get(ENV, "SPIN2_NATIVE_TEST", "0")=="1"
    @testset "Thin and Schur complements" begin
        dir=joinpath(root, "spatial")
        T.withkernel(dir, true) do lib
            s=T.inputs(T.readtrial(dir, "seed10"))
            tab = T.table(s.sp, 2, 2maximum(s.sp)+4, 1)
            @test tab.n>0
            block, cut = T.gridblock(lib, tab, s, nothing)
            @test last(block.w)>cut
            B=T.growhalf(lib, T.initialhalf(T.readtrial(dir, "ky15")))
            W = T.joint(B, B, 0)
            @test W.n==2021
            M = T.jointmatrix(W)
            top = first(first(T.proposal(M, 1)))
            cutoff = top-26/15
            split = T.splitbasis(W, cutoff, 0.3)
            @test length(split.starts)==34
            vals = T.certify(lib, M, cutoff, 0.3, split)
            @test length(vals)==5
            @test last(vals) ≈ 14.340332225733055
        end
    end
end
