@testset "coupled displacement and mass allocation" begin
    Q = Rational{BigInt}
    # Two singlets with algebraic eigenvalues 1 and y, one charged
    # pair and residual mass whose coefficient need not be integral.
    groups = [(1, Q(0)), (2, Q(1//16))]
    for y in Q.([-2//3, 0, 1//3, 9//10, 1]), a in Q.([0, 1//20, 1//5])
        r = 1-a+a*y
        v = a*(1-a)*(1-y)^2
        total = 1+y^4+2*(1//2)^4+(3//2)*(1//3)^4
        desired = 1+y^6+2*(1//2)^6+(3//2)*(1//3)^6
        head(z) = ((r+z)^4, (r+z)^4)
        forced(z) = max(Q(0), r-v/z)^4
        vals = Pilot.coupled_lift(total, 3//2, r^4, groups, head, forced)
        @test desired <= vals.coupled <= vals.separate
    end

    # A two-level singlet trial and two twisted quartets. The projected
    # trace gives each quartet coefficient six. Use the exponential
    # enclosure in the adverse direction for each side of the test.
    ex = Pilot.Scalar.exponential
    for gap in Q.([1//10, 1//2, 2]), a in Q.([0, 1//10, 1//3])
        row = Q[a*gap, a*gap, a*(1-a)*gap^2, 1, 2]
        total = 1+last(ex(-2gap))+6*last(ex(-2))+6*last(ex(-4))
        desired = 1+first(ex(-3gap))+6*first(ex(-3))+6*first(ex(-6))
        vals = Pilot.thermal(total, 2, 3, row)
        @test desired <= vals.coupled <= vals.separate
    end

    # The beta-ten auxiliary data fail the old comparison by a small
    # margin. Coupling the two estimates must close this step.
    row = Pilot.Scalar.row("1.01180032 1.01180035 .00002131 .91676195 .92964356 .89103071")
    step = Pilot.comparison(10, row)
    @test step.coupled < 2119//1000 < step.target < step.result
    @test step.result == 212663956724623//100000000000000
end
