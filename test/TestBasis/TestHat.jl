@testset "Periodic Hat basis" begin
    using IntervalArithmetic

    using RigorousInvariantMeasures
    using RigorousInvariantMeasures:
        HatFunction, HatFunctionOnTorus, IntervalOnTorus, nonzero_on, is_refinement

    f = HatFunction(1.0, 2, 3)
    @test f(1.5) == 0.5
    @test isequal_interval(f(interval(1, 1.5)), interval(0, 0.5))

    f = HatFunctionOnTorus(0.125, 0.25, 0.375)
    x = IntervalOnTorus(interval(0.375, 1.1875))
    @test isequal_interval(f(x), interval(0, 0.5))

    @test isequal_interval(f(IntervalOnTorus(interval(0, 1))), interval(0, 1))

    f = HatFunctionOnTorus(0.125, 0.25, 0.375)
    x = IntervalOnTorus(interval(3.1875, 3.25))
    @test isequal_interval(f(x), interval(0.5, 1))

    f = HatFunctionOnTorus(0, 0.125, 0.25)
    x = IntervalOnTorus(interval(0, 0.0625))
    @test isequal_interval(f(x), interval(0, 0.5))

    f = HatFunctionOnTorus(0.875, 0, 0.125)
    x = IntervalOnTorus(interval(0, 0.0625))
    @test isequal_interval(f(x), interval(0.5, 1))

    f = HatFunctionOnTorus(0.875, 0, 0.125)
    x = IntervalOnTorus(interval(0.9375, 1))
    @test isequal_interval(f(x), interval(0.5, 1))

    B = Hat(4)
    @test nonzero_on(B, (interval(0.1, 0.3), NaN)) == (1, 3)
    @test nonzero_on(B, (interval(0, 1), NaN)) == (1, 4)
    @test nonzero_on(B, (interval(0.3, 0.31), NaN)) == (2, 3)

    @test is_refinement(Hat(8), Hat(4))
    @test is_refinement(Hat(8), Hat(8))
    @test !is_refinement(Hat(4), Hat(8))

    B8 = Hat(8)
    @test B8 isa Hat{Lipschitz,Linf}
    @test strong_norm(B8) == Lipschitz
    @test weak_norm(B8) == Linf
    @test aux_norm(B8) == L1
    @test Hat(8; strong = Lipschitz, weak = L1) isa Hat{Lipschitz,L1}
    @test weak_norm(Hat(8; weak = L1)) == L1
    @test Hat(LinRange(0.0, 1.0, 9)).p == B8.p
    @test RigorousInvariantMeasures.aux_normalized_projection_error(B8) == 1 / 16
    @test RigorousInvariantMeasures.strong_weak_bound(B8) == Float64(16)
    @test RigorousInvariantMeasures.aux_weak_bound(B8) == 1.0
    @test RigorousInvariantMeasures.weak_by_strong_and_aux_bound(B8) == (1.0, 1.0)


    # normbound in the strong (Lipschitz) and aux (L¹) norms of a piecewise-linear function
    # on the torus, from its values at the nodes: the seminorm is the largest |Δv|·8 over the
    # 8 pieces, the wrap-around piece included; the L¹ trapezoid sum is exact for a function
    # of one sign.
    v = [Base.cospi(2 * (i - 1) / 8) for i = 1:8]
    lip = maximum(abs(v[mod1(i + 1, 8)] - v[i]) * 8 for i = 1:8)
    @test normbound(B8, Lipschitz, v) >= lip
    @test normbound(B8, Lipschitz, v) <= lip * (1 + 1e-14)
    # a jump only across the wrap-around piece is seen
    w = [0.0, 0, 0, 0, 0, 0, 0, 1]
    @test normbound(B8, Lipschitz, w) == 8
    @test normbound(B8, L1, ones(8)) >= 1 && normbound(B8, L1, ones(8)) <= 1 + 1e-15
    @test normbound(B8, L1, w) >= 1 / 8 && normbound(B8, L1, w) <= 1 / 8 + 1e-15
    # with a change of sign the trapezoid sum is an upper bound: alternating ±1 has L¹ norm 1/2
    alt = [(-1.0)^i for i = 1:8]
    @test normbound(B8, L1, alt) >= 0.5

    # ∫ φ_i = 1/n for every hat of the circle, so the integral of the function 1 is 1 (until
    # 2026-12-01 evaluate_integral(B::Hat, i, T) returned i/n, and this integral was 4.5)
    @test all(RigorousInvariantMeasures.evaluate_integral(B8, i, Float64) == 1 / 8 for i = 1:8)
    @test RigorousInvariantMeasures.integral(B8, ones(8)) == 1
    @test [RigorousInvariantMeasures.evaluate_integral(B8, i, Float64) for i = 1:8] ==
          mid.(vec(collect(integral_covector(B8))))

    # the dual of the doubling map: two preimages of each of the 8 nodes, labelled by node,
    # with |T'| = 2 at each
    D2 = mod1_dynamic(x -> 2x)
    dual = RigorousInvariantMeasures.Dual(B8, D2; ϵ = 1e-14, max_iter = 100)
    @test length(dual) == 16
    @test eltype(dual) == Tuple{Int,Tuple{Interval,Interval}}
    items = collect(dual)
    @test length(items) == 16
    @test all(in_interval(2, d) for (_, (_, d)) in items)
    @test sort([i for (i, _) in items]) == sort(repeat(1:8, 2))


    # the partition must be 0, 1/n, …, 1 with n a power of two
    @test_throws ArgumentError Hat(6)
    @test_throws ArgumentError Hat(LinRange(0.0, 1.0, 7))
    @test_throws ArgumentError Hat([0.0, 0.25, 0.5, 0.875, 1.0])
    @test Hat([0.0, 0.25, 0.5, 0.75, 1.0]).p == Hat(4).p
end
