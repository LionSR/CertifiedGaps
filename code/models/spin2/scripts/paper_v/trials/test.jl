# Small independent checks. No external archive or matrix kernels are required.
using Test
include("run.jl")
const PV = PaperVTrials

@testset "Dyadic matrix bounds" begin
    limit = 1 << 53
    x = PV.Ball([limit -limit; limit-1 1], -53)
    y = PV.Ball([1 2; 3 4], 0)
    z = x*y
    exact = big.(x.x)*big.(y.x)*PV.pow2(x.e+y.e)
    delta = exact - big.(z.x)*PV.pow2(z.e)
    @test sum(abs2, delta) <= (z.rad//PV.ONE)^2
    @test PV.pairing(x, y) == (exact[1, 1]+exact[2, 2], 0)
    @test_throws AssertionError PV.Ball(fill(limit+1, 1, 1), 0)
    @test_throws AssertionError PV.add([x, PV.Ball(y.x, 11)])
    @test PV.uproot((big(1)<<119)+1)^2 >= (big(1)<<119)+1
end

@testset "Two cyclic moment evaluations" begin
    # Scalar transfer K(s,t)=s+s²t gives n*j!/(n-j) binomial(n-j,j).
    one = PV.Ball(ones(Int, 1, 1), 0)
    zero = PV.Ball(zeros(Int, 1, 1), 0)
    n = 16
    A = PV.short_moments(Dict((0, 0)=>one, (1, 1)=>one), n)
    B = PV.balanced([one, one, zero, zero, zero, zero, zero], n)
    for j in 0:6
        expected = n*factorial(j)*binomial(n-j, j)//(n-j)
        for (c, r) in (A[j+1], B[j+1])
            @test abs(c-expected) <= r
        end
    end
end

@testset "Twisted phases and parity" begin
    @test PV.phase(160, 80) == (0, 1)
    @test PV.phase(160, 160) == (-1, 0)
    x, y = PV.phase(160, 40)
    @test abs(x-y) <= PV.pow2(-60)
    @test abs(2*x*y-1) <= PV.pow2(-60)
    @test PV.parity(-3) == -1
end
