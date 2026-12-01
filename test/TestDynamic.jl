using Test
using IntervalArithmetic
using RigorousInvariantMeasures
using RigorousInvariantMeasures: is_full_branch, is_increasing

@testset "Dynamics" begin
    using IntervalArithmetic

    D = mod1_dynamic(x -> 2 * x)

    @test D.branches[1].f(0.1) == 0.2
    @test derivative(D.branches[1].f)(0.1) == 2.0

    let r = RigorousInvariantMeasures.intersect_domain(D, interval(0.0))
        @test isequal_interval(r[1], interval(0.0))
        @test isempty_interval(r[2])
    end
    @test all(
        isequal_interval.(
            RigorousInvariantMeasures.intersect_domain(D, interval(0.4, 0.6)),
            [interval(0.4, 0.5); interval(0.5, 0.6)],
        ),
    )

    @test RigorousInvariantMeasures.intersect_domain_bool(D, interval(0.0)) == [true; false]
    @test RigorousInvariantMeasures.intersect_domain_bool(D, interval(0.4, 0.6)) ==
          [true; true]


    @test Tuple(
        RigorousInvariantMeasures.dfly(
            RigorousInvariantMeasures.Lipschitz,
            RigorousInvariantMeasures.L1,
            D,
        ),
    ) == (0.5, 0.0)
    @test Tuple(
        RigorousInvariantMeasures.dfly(
            RigorousInvariantMeasures.TotalVariation,
            RigorousInvariantMeasures.L1,
            D,
        ),
    ) == (0.5, 0.0)
    @test strong_kind(
        RigorousInvariantMeasures.dfly(
            RigorousInvariantMeasures.TotalVariation,
            RigorousInvariantMeasures.L1,
            D,
        ),
    ) === VarInterval

    D = PwMap([x -> x^2 + 0.25, x -> 4 * x - 2, x -> 4 * x - 3], [0, 0.5, 0.75, 1])

    D = PwMap([x -> 2 * x, x -> 2 - 2 * x], [@interval(0), @interval(0.5), @interval(1)])

    @test is_increasing(D.branches[1]) == true
    @test is_increasing(D.branches[2]) == false

    D = mod1_dynamic(x -> 3.5x)

    @test length(D.branches) == 4
    @test all(in_interval.([0, 2 / 7, 4 / 7, 6 / 7], [D.branches[i].X[1] for i = 1:4]))
    @test all(in_interval.([2 / 7, 4 / 7, 6 / 7, 1], [D.branches[i].X[2] for i = 1:4]))
    @test D.branches[2].f(0.5) == 0.75
    @test all(in_interval.([0, 0, 0, 0], [D.branches[i].Y[1] for i = 1:4]))
    @test all(in_interval.([1, 1, 1, 0.5], [D.branches[i].Y[2] for i = 1:4]))

    @test [is_increasing(D.branches[i]) for i = 1:4] == [1, 1, 1, 1]

    @test is_full_branch(D) == false

    D = mod1_dynamic(x -> 3.5x + 0.5)
    @test all(in_interval.([0, 1 / 7, 3 / 7, 5 / 7], [D.branches[i].X[1] for i = 1:4]))
    @test all(in_interval.([1 / 7, 3 / 7, 5 / 7, 1], [D.branches[i].X[2] for i = 1:4]))
    @test D.branches[end].f(1) == 1
    @test all(in_interval.([0.5, 0, 0, 0], [D.branches[i].Y[1] for i = 1:4]))
    @test all(in_interval.([1, 1, 1, 1], [D.branches[i].Y[2] for i = 1:4]))
    @test [is_increasing(D.branches[i]) for i = 1:4] == [1, 1, 1, 1]

    @test is_full_branch(D) == false

    D = mod1_dynamic(x -> -3.5x + 0.5)
    @test all(in_interval.([0, 1 / 7, 3 / 7, 5 / 7], [D.branches[i].X[1] for i = 1:4]))
    @test all(in_interval.([1 / 7, 3 / 7, 5 / 7, 1], [D.branches[i].X[2] for i = 1:4]))
    @test D.branches[end].f(5 / 7) == 1
    @test all(in_interval.([0.5, 1, 1, 1], [D.branches[i].Y[1] for i = 1:4]))
    @test all(in_interval.([0, 0, 0, 0], [D.branches[i].Y[2] for i = 1:4]))
    @test [is_increasing(D.branches[i]) for i = 1:4] == [0, 0, 0, 0]

    D0 = mod1_dynamic(x -> 2 * x)
    D = D0 ∘ D0

    @test is_full_branch(D0) == true
    @test is_full_branch(D) == true
    @test all(
        isequal_interval.(
            RigorousInvariantMeasures.domain(D),
            (interval(0), interval(1)),
        ),
    )

    A, B, C = RigorousInvariantMeasures.preimages_and_derivatives(
        [0.0, 0.1],
        D;
        ϵ = 1e-13,
        max_iter = 100,
    )
    @test all(in_interval.([0, 0.025, 0.25, 0.275, 0.5, 0.525, 0.75, 0.775], A))
    @test B == [1, 2, 1, 2, 1, 2, 1, 2]
    @test C == fill(4, 8)

    T = mod1_dynamic(x -> 1 - 2 * x)

    D = D0 ∘ T
    @test is_full_branch(D) == true

    A, B, C = RigorousInvariantMeasures.preimages_and_derivatives(
        [0.0, 0.1],
        D;
        ϵ = 1e-13,
        max_iter = 100,
    )
    @test all(in_interval.([0, 0.225, 0.25, 0.475, 0.5, 0.725, 0.75, 0.975], A))
    @test B == [2, 1, 2, 1, 2, 1, 2, 1]
    @test C == fill(-4, 8)

    D = T ∘ D0
    @test is_full_branch(D) == true
    @test mid.(A) ≈ [0, 0.225, 0.25, 0.475, 0.5, 0.725, 0.75, 0.975]
    @test B == [2, 1, 2, 1, 2, 1, 2, 1]
    @test C == fill(-4, 8)

    D = T ∘ T

    @test is_full_branch(D) == true

    A, B, C = RigorousInvariantMeasures.preimages_and_derivatives(
        [0.0, 0.1],
        D;
        ϵ = 1e-13,
        max_iter = 100,
    )
    @test mid.(A) ≈ [0, 0.025, 0.25, 0.275, 0.5, 0.525, 0.75, 0.775]
    @test B == [1, 2, 1, 2, 1, 2, 1, 2]
    @test C == fill(4, 8)



    # Lanford map, so that we test also something that is not linear
    f = x -> 2 * x + 0.5 * x * (1 - x)
    D0 = mod1_dynamic(f)
    D = D0 ∘ D0 ∘ D0
    A, B = RigorousInvariantMeasures.preimages([0.0, 0.5], D; ϵ = 1e-13, max_iter = 100)
    g(x) = f(x) - floor(f(x))
    @test all(in_interval.(fill(0.5, 8), g.(g.(g.(A[2:2:end])))))

    @test all(
        in_interval.(
            [
                0.0,
                0.07389363935392047,
                0.18200396341631753,
                0.28117073603385473,
                0.4384471871911697,
                0.5287080193012084,
                0.6633983486837269,
                0.7902622123165944,
                1.0,
            ],
            endpoints(D),
        ),
    )

    let bs = [branch(D.E, k)(interval(0.2)) for k = 1:nbranches(D)]
        @test isempty_interval(bs[1])
        @test isempty_interval(bs[2])
        @test isequal_interval(bs[3], g(g(g(interval(0.2)))))
        @test all(isempty_interval.(bs[4:end]))
    end

    D = mod1_dynamic(x -> 2 * x)

    @test D.full_branch == true
    @test D.branches[1].f(0.125) == 0.25
    @test D.branches[2].f(0.5 + 0.125) == 0.25
    @test derivative(D.branches[1].f, 0.1) == 2.0
    @test derivative(D.branches[2].f, 0.1) == 2.0

    @test in_interval(0, D.branches[1].X[1])
    @test in_interval(0, D.branches[1].Y[1])

    @test in_interval(0.5, D.branches[1].X[2])
    @test in_interval(1, D.branches[1].Y[2])

    @test in_interval(0.5, max_inverse_derivative(D))
    @test 0 <= max_distortion(D)

    # Testing composedPwMap

    D1 = mod1_dynamic(x -> 2x)
    D2 = mod1_dynamic(x -> 3x)

    E = RigorousInvariantMeasures.composedPwMap(D1, D2)

    @test all(in_interval.(0:1/6:1, endpoints(E)))
    @test all(
        all(isequal_interval.(b.Y, (interval(0), interval(1)))) for b in E.branches
    )
    @test E.branches[4].f(0.5) == 0
    @test E.branches[4].f(2 / 3) == 1

    D3 = mod1_dynamic(x -> (1 - x)^2 + (1 - x))

    E = RigorousInvariantMeasures.composedPwMap(D1, D3)
    @test all([in_interval(1.0, b.f(b.X[1])) for b in E.branches])
    @test all([isapprox(mid(b.f(b.X[2])), 0.0, atol = 1e-8) for b in E.branches])

    # D3 decreases and D1 increases, so every composed branch decreases, from 1 to 0
    # (until 2026-11-30 each was given Y = (0, 1) and increasing = true, those of D1)
    @test all(!b.increasing for b in E.branches)
    @test all(in_interval(1, b.Y[1]) && in_interval(0, b.Y[2]) for b in E.branches)

    x = 0.3
    @test E.branches[1].f(x) == 2 * ((1 - x)^2 + (1 - x) - 1) - 1
    @test E.branches[2].f(x) == 2 * ((1 - x)^2 + (1 - x) - 1)
    @test E.branches[3].f(x) == 2 * ((1 - x)^2 + (1 - x)) - 1
    @test E.branches[4].f(x) == 2 * ((1 - x)^2 + (1 - x))
end

@testset "composedPwMap: Lorenz ∘ Lorenz, and full_branch checked" begin
    # Both branches of the Lorenz map decrease, so the composed branches increase; Y must
    # enclose the composed map at the ends of each piece.
    L = Lorenz()
    E = RigorousInvariantMeasures.composedPwMap(L, L)
    @test all(b.increasing for b in E.branches)
    @test all(
        !isdisjoint_interval(b.Y[k], b.f(b.X[k])) for b in E.branches for k = 1:2
    )

    # full_branch = true is refused when the enclosures exclude it (until 2026-11-30 it was
    # accepted unchecked), and accepted when they allow it
    @test_throws ArgumentError PwMap([x -> 1.5x, x -> 1.5x - 1], [0, 2 / 3, 1]; full_branch = true)
    @test is_full_branch(PwMap([x -> 2x, x -> 2x - 1], [0, 0.5, 1]; full_branch = true))
end

@testset "FastLorenz" begin
    using IntervalArithmetic
    using RigorousInvariantMeasures: fastpow

    α = 51 / 64

    # The identity at zero is what the branch in fastpow is for: log of the thin
    # zero is -∞, so the unguarded exp(α log x) returns the empty interval.
    @test isthinzero(fastpow(interval(0.0), α))
    @test isempty_interval(exp(interval(α) * log(interval(0.0))))

    # Away from zero fastpow and ^ enclose the same number.
    for x in [0.125, 0.25, 0.375, 0.5, 0.75]
        @test !isempty_interval(intersect_interval(fastpow(interval(x), α), interval(x)^α))
    end

    D = Lorenz()
    E = FastLorenz()
    @test nbranches(E) == nbranches(D)
    @test all(isequal_interval.(endpoints(E), endpoints(D)))

    # Both branches of the two maps enclose the same function.
    for (x, j) in [(0.1, 1), (0.3, 1), (0.6, 2), (0.9, 2)]
        y_slow = D.branches[j].f(interval(x))
        y_fast = E.branches[j].f(interval(x))
        @test !isempty_interval(intersect_interval(y_slow, y_fast))
    end

    @testset "CircleMap" begin
        RIM = RigorousInvariantMeasures
        D = mod1_dynamic(x -> 2x + x * (1 - x) / 2)
        @test D isa PwMap && !(D isa CircleMap) && circle_smoothness(D) === nothing
        # T'(0+) = 5/2 and T'(1-) = 3/2: continuous on the circle, not C^1
        @test circle_smoothness(CircleMap(D, 0)) == 0
        @test_throws ArgumentError CircleMap(D, 1)
        @test_throws ArgumentError mod1_dynamic(x -> 2x + x * (1 - x) / 2; circle_smoothness = 1)
        Dc = mod1_dynamic(x -> 2x + RIM.sinpi(2x) / 20; circle_smoothness = 4)
        @test Dc isa CircleMap{4} && Dc isa PwMap && circle_smoothness(Dc) == 4
        @test is_full_branch(Dc) && RIM.nbranches(Dc) == 2
        @test_throws ArgumentError CircleMap(D, -1)

        # real-analytic on the circle: checked only through order CIRCLE_ANALYTIC_CHECK_ORDER
        Dω = mod1_dynamic(x -> 2x + RIM.sinpi(2x) / 20; circle_smoothness = :ω)
        @test Dω isa CircleMap{:ω} && circle_smoothness(Dω) === :ω
        @test circle_smooth_of_order(Dω, 7) && circle_smooth_of_order(Dω, :ω)
        @test circle_smooth_of_order(Dc, 4) && !circle_smooth_of_order(Dc, 5)
        @test !circle_smooth_of_order(Dc, :ω) && !circle_smooth_of_order(D, 0)
        @test_throws ArgumentError CircleMap(D, :ω)
        @test_throws ArgumentError CircleMap(Dω, :analytic)
    end
end

@testset "PwMap: Taylor expansion, preimages, orientation, rescaled branches" begin
    import TaylorSeries
    D = PwMap([x -> 2x, x -> 2x - 1], [interval(0), interval(1) / 2, interval(1)])
    @test sprint(show, D) == "Piecewise-defined dynamic with 2 branches"

    # the Taylor expansion of a PwMap: on one branch the value and the derivative of that
    # branch; across the discontinuity the hull of the two branches
    t = D(TaylorSeries.Taylor1([interval(0.1, 0.2), interval(1)], 1))
    @test isequal_interval(t[0], interval(0.2, 0.4)) && isequal_interval(t[1], interval(2))
    t = D(TaylorSeries.Taylor1([interval(0.4, 0.6), interval(1)], 1))
    @test issubset_interval(interval(0, 0.2), t[0]) && issubset_interval(interval(0.8, 1), t[0])
    @test isequal_interval(t[1], interval(2))
    # so the generic derivative interface works on a PwMap
    @test isequal_interval(RigorousInvariantMeasures.derivative(D, interval(0.7)), interval(2))
    # restrict intersects the constant term only
    r = RigorousInvariantMeasures.restrict(interval(0, 0.15),
                                           TaylorSeries.Taylor1([interval(0.1, 0.2), interval(1)], 1))
    @test isequal_interval(r[0], interval(0.1, 0.15)) && isequal_interval(r[1], interval(1))
    # branch(D, k) evaluates the k-th branch on the part of the argument in its domain
    @test isequal_interval(RigorousInvariantMeasures.branch(D, 2)(interval(0.25, 0.75)), interval(0, 0.5))

    # preim(D, k, y): the preimage of y in branch k
    @test in_interval(0.15, (@test_deprecated RigorousInvariantMeasures.preim(D, 1, 0.3)))
    @test in_interval(0.65, (@test_deprecated RigorousInvariantMeasures.preim(D, 2, 0.3)))

    # a map with one increasing and one decreasing branch has no single orientation
    Tent = PwMap([x -> 2x, x -> 2 - 2x], [interval(0), interval(1) / 2, interval(1)])
    @test_throws ErrorException RigorousInvariantMeasures.is_increasing(Tent)

    @test RigorousInvariantMeasures.plottable(D)(0.3) ≈ 0.6

    # a rescaled branch y ↦ (f(a + wy) - a)/w has the derivative of f at a + wy
    r = RigorousInvariantMeasures.RescaledBranch(x -> x^2, interval(0.5), interval(0.25))
    dr = RigorousInvariantMeasures.derivative(r, interval(0.4))
    @test in_interval(1.2, dr) && diam(dr) < 1e-14
    ry = r(interval(0.4))
    @test in_interval(-0.56, ry) && diam(ry) < 1e-14

    # mod1_dynamic checks monotonicity: a non-monotone lift fails the check, a lift whose
    # derivative cannot be evaluated by TaylorSeries fails with the MethodError
    @test_throws AssertionError mod1_dynamic(x -> 2x + 0.5 * RigorousInvariantMeasures.sinpi(2x))
    @test_throws MethodError mod1_dynamic(x -> 2x + Float64(0.1x))
end
