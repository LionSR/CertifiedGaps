using Test
include(joinpath(@__DIR__, "..", "scripts", "paper_v", "run.jl"))
const S=Scalar

@testset "Paper V directed rounding" begin
    @test S.exact("-.0003381")==-3381//10000000
    @test S.exact("1/3")==1//3
    @test S.down(-1//3)<=-1//3<=S.up(-1//3)
    @test S.exponential(-41)==(0, 1//S.GRID)
    @test S.exponential(0)==(1-1//S.GRID, 1+1//S.GRID)
    @test S.series(0)==(1, 1)
    @test S.power(4, 3//2)==8+1//S.GRID
    @test S.power(4, 3//2, S.FINE)==8
    @test_throws AssertionError S.power(-1, 1//2)
    @test_throws AssertionError S.interval(16, S.TIME[16][2], 1//100, 0)
    @test_throws AssertionError S.lift(S.Q(1), 2, S.Q(1), S.Q(1), [(2, S.Q(1))], S.GRID)
end

@testset "Paper V scalar reference replay" begin
    # Exact output of finite.all_steps(), scaled by 10^14.
    expected=[
        313208565306490,
        274907979070159,
        273069362594666,
        244330416780059,
        230431382507800,
        212652944039074,
        194604430128147,
        176763928120793,
        164369667481989,
        158151606835977,
        125779221988940,
        135884542492315,
        107176010951277,
    ]
    result=S.finite()
    @test result.values[2:end] .* S.GRID==expected
    @test result.shifted==26695411161771//25000000000000
    printed=S.finite(true)
    @test floor.(Int, (printed.values[2:end] .- printed.scores) .* 10^12) == [
        46154,
        47147,
        69785,
        64224,
        18879,
        29272,
        23647,
        6862,
        44570,
        75850,
        16520,
        52019,
        79929,
    ]
    @test floor.(Int, S.continuation() .* 10^12) ==
          [146425202, 142406057, 54152306, 9521815, 512306, 14720, 98785]
end

if !isempty(ARGS)
    @testset "Paper V archived enclosures" begin
        root=first(ARGS)
        archive(root)
        dir=joinpath(root, "long", "spectra")
        S.check_inputs(root, dir)
        @test_throws AssertionError S.interval(160, 0, 0, 0)
        @test_throws AssertionError S.interval(256, 0, 0, 0)
    end
end
