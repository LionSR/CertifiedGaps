include(joinpath(@__DIR__, "..", "src", "Pilot.jl"))

@testset "spatial comparison from supplied scalar rows" begin
    for b in (5, 7, 10, 15, 22)
        p = Pilot.comparison(b, Pilot.Scalar.SPACE[b])
        @test p.result <= p.target
        @test iseven(p.n) && iseven(p.m)
    end
    # A better estimate on both twisted modes can compensate for larger
    # singlet variance. These inputs are rational fixtures for the comparison.
    row = Pilot.Scalar.row("1.01970557 1.01970558 .00001741 .898665 .9022698 .861366")
    p = Pilot.comparison(7, row)
    @test 2424//1000 < p.result < 2425//1000
    @test p.result < p.target
    row[1] = -1
    @test_throws AssertionError Pilot.comparison(7, row)
end

@testset "checked payload" begin
    t = Dict{String,Any}(
        "beta" => "7", "multiplets" => "1", "steps" => "2",
        "spins" => ["1"], "q" => ["0"], "T" => ["1"],
        "X2" => ["2"], "W" => ["3"], "Wp" => ["4"],
    )
    row = Pilot.Scalar.SPACE[7]
    h = Pilot.fingerprint(t, row)
    t["W"] = ["0"]
    @test Pilot.fingerprint(t, row) != h
    t["W"] = ["3"]
    a = copy(row)
    a[6] += 1//10^8
    @test Pilot.fingerprint(t, a) != h
    @test Pilot.fingerprint(t, Tuple(row)) == h
end
