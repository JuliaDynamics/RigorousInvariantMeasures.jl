@testset "TestPwMapInducedLSV" begin
    using RigorousInvariantMeasures
    T = Float64

    # ShootingLSV at α = 0: the left branch is x ↦ 2x, so the orbit of 1/2 backwards is
    # 1/4, 1/8, …, and x[i] = 2^-(22-i) for i ≥ 2
    orbit = RigorousInvariantMeasures.ShootingLSV(20, 0.5, 0.0)
    @test all(in_interval.([0.5^(20 - i + 2) for i = 2:20], orbit[2:end]))

    # at α = 1/2 the enclosures are an orbit: T(x[j]) meets x[j+1] and T(x[n]) contains y
    α, n = 0.5, 8
    orbit = RigorousInvariantMeasures.ShootingLSV(n, 0.5, α)
    Tl(x) = RigorousInvariantMeasures.LSV_left(x; α)
    @test issubset_interval(orbit[1], interval(0.5, 1))
    @test all(issubset_interval(x, interval(0, 0.5)) for x in orbit[2:end])
    @test !isempty_interval(intersect_interval(RigorousInvariantMeasures.LSV_right(orbit[1]), orbit[2]))
    @test all(!isempty_interval(intersect_interval(Tl(orbit[j]), orbit[j+1])) for j = 2:n-1)
    @test in_interval(0.5, Tl(orbit[n]))
    @test all(diam(x) < 1e-12 for x in orbit)

    D = RigorousInvariantMeasures.PwDynamicApproxInducedLSV(0.0, 10; T = T)

    @test RigorousInvariantMeasures.is_full_branch(D) == true

    for (i, br) in enumerate(reverse(branches(D))[1:end-1])
        @test br.X == (Interval{T}(0.5 + 0.5^(i + 1)), Interval{T}(0.5 + 0.5^(i)))
    end

    test_br = reverse(branches(D))

    x = (test_br[2].X[1] + test_br[2].X[2]) / 2
    @test in_interval(0.75, test_br[2].f(x))

    x = (test_br[3].X[1] + test_br[3].X[2]) / 2
    @test in_interval(0.75, test_br[3].f(x))

    br = test_br[end]
    x = (br.X[1] + br.X[2]) / 2
    @test in_interval(0.75, br.f(x))

    @test RigorousInvariantMeasures.LSV_left(0.0; α = 0.1) == 0.0
    @test RigorousInvariantMeasures.LSV_left(0.5; α = 0.1) == 1.0
    @test RigorousInvariantMeasures.LSV_right(0.5) == 0.0
    @test RigorousInvariantMeasures.LSV_right(1.0) == 1.0



    ϕ = RigorousInvariantMeasures.CoordinateChangePwMap()
    ψ = RigorousInvariantMeasures.InvCoordinateChangePwMap()

    @test ϕ.branches[1].f(0.5) == 0.0
    @test ϕ.branches[1].f(1.0) == 1.0
    @test ψ.branches[1].f(0.0) == 0.5
    @test ψ.branches[1].f(1.0) == 1.0

    part_zero_one = collect(0:1/1024:1)
    part_half_one = collect(0.5:1/2048:1)

    preim_part_zero_one, label = RigorousInvariantMeasures.preimages(
        part_zero_one,
        ϕ.branches[1],
        1:1024;
        ϵ = 0.00001,
        max_iter = 100,
    )
    @test all(in_interval.(part_half_one[1:end-1], preim_part_zero_one))

    preim_part_half_one, label = RigorousInvariantMeasures.preimages(
        part_half_one,
        ψ.branches[1],
        1:1024;
        ϵ = 0.00001,
        max_iter = 100,
    )
    @test all(in_interval.(part_zero_one[1:end-1], preim_part_half_one))


    D = RigorousInvariantMeasures.RescaledApproxInducedLSV(0.0, 10; T = Float64)

    for (i, br) in enumerate(reverse(branches(D.E))[1:end-1])
        @test br.X == (Interval{T}(0.0 + 0.5^(i)), Interval{T}(0.0 + 0.5^(i - 1)))
    end


end
