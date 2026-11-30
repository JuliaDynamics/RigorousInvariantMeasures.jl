@testset "Non Periodic Hat basis" begin
    using IntervalArithmetic

    using RigorousInvariantMeasures
    using RigorousInvariantMeasures:
        HatFunction, HatFunctionOnTorus, IntervalOnTorus, nonzero_on, is_refinement

    f = HatFunction(1.0, 2, 3)
    @test f(1.5) == 0.5
    @test isequal_interval(f(interval(1, 1.5)), interval(0, 0.5))

    f = HatFunction(0.125, 0.25, 0.375)
    x = interval(0.1875, 0.25)
    @test isequal_interval(f(x), interval(0.5, 1))

    f = HatFunction(0, 0.125, 0.25)
    x = interval(0, 0.0625)
    @test isequal_interval(f(x), interval(0, 0.5))

    B = HatNP(4)

    @test B isa HatNP{Lipschitz,Linf}
    @test strong_norm(B) == Lipschitz
    @test weak_norm(B) == Linf
    @test aux_norm(B) == L1
    @test HatNP(4; strong = Lipschitz, weak = L1) isa HatNP{Lipschitz,L1}
    @test HatNP(LinRange(0.0, 1.0, 5)).p == B.p
    @test length(B) == 5
    @test nonzero_on(B, (interval(0.1, 0.3), NaN)) == (1, 3)
    @test nonzero_on(B, (interval(0, 1), NaN)) == (1, 5)
    @test nonzero_on(B, (interval(0.3, 0.31), NaN)) == (2, 3)
    @test nonzero_on(B, (interval(0.9, 0.91), NaN)) == (4, 5)

    @test is_refinement(HatNP(8), HatNP(4))
    @test is_refinement(HatNP(8), HatNP(8))
    @test !is_refinement(HatNP(4), HatNP(8))

    ϕ = B[1]
    @test ϕ(0.0) == 1.0
    @test ϕ(0.25) == 0.0
    @test ϕ(-0.25) == 0.0

    ϕ = B[5]
    @test ϕ(1.0) == 1.0
    @test ϕ(0.75) == 0.0
    @test ϕ(1.25) == 0.0

    ϕ = B[3]
    @test ϕ(0.5) == 1.0
    @test ϕ(0.25) == 0.0
    @test ϕ(0.75) == 0.0

    # ∫ of the hats on the nodes k/4: h = 1/4 inside, h/2 at the ends (each end hat is cut
    # at 0 or 1); until 2026-11-30 every weight was 1/5.
    w = vec(collect(integral_covector(B)))
    @test all(in_interval(e, x) for (e, x) in zip([1 / 8, 1 / 4, 1 / 4, 1 / 4, 1 / 8], w))
    @test in_interval(1, sum(w))
    @test all(in_interval(0, sum(w .* v)) for v in RigorousInvariantMeasures.AverageZero(B))
    @test length(collect(RigorousInvariantMeasures.AverageZero(B))) == 4
    Bp = HatNP([0.0, 0.25, 0.75, 1.0])
    @test all(in_interval(e, x) for (e, x) in zip([1 / 8, 3 / 8, 3 / 8, 1 / 8], vec(collect(integral_covector(Bp)))))
    @test_throws ArgumentError collect(RigorousInvariantMeasures.AverageZero(Bp))
    @test one_vector(B) == ones(5)

    D = mod1_dynamic(x -> 2 * x)

    B = HatNP(4)

    @test RigorousInvariantMeasures.strong_norm(B) == Lipschitz
    @test RigorousInvariantMeasures.weak_norm(B) == Linf
    @test RigorousInvariantMeasures.aux_norm(B) == L1

    BU = Ulam(4)
    BH = HatNP(4)
    v = ones(4)
    @test RigorousInvariantMeasures.change_of_basis(BU, BH, v) == ones(5)


    @test in_interval(0.125, RigorousInvariantMeasures.evaluate_integral(B, 1, Float64))
    @test in_interval(0.25, RigorousInvariantMeasures.evaluate_integral(B, 2, Float64))
    @test in_interval(1, RigorousInvariantMeasures.integral(B, ones(5)))

    Q = DiscretizedOperator(B, D)

    @test Q.L[:, 1] == [0.5; 0.25; 0; 0; 0]
    @test Q.L[:, 2] == [0.0; 0.25; 0.5; 0.25; 0]
    @test Q.L[:, 3] == [0.5; 0.25; 0.0; 0.25; 0.5]
    @test Q.L[:, 4] == [0; 0.25; 0.5; 0.25; 0.0]
    @test Q.L[:, 5] == [0; 0; 0; 0.25; 0.5]

    B = HatNP(2^10)
    Q = DiscretizedOperator(B, D)

    norms = powernormbounds(B, D, Q = Q)
    # With the average-zero vectors 2e₁ - eⱼ, e₁ - eₙ of the corrected weights (2026-11-30)
    # the computed norms are 2^(11-k) - 1 for k ≤ 10, and first fall below 1 at k = 11; with
    # the earlier e₁ - eⱼ, not average zero for these weights, they did at k = 10.
    @test norms[11] < 1.0
    @test all(norms[1:10] .>= 1.0)

    @test RigorousInvariantMeasures.invariant_measure_strong_norm_bound(B, D) == 0.0
end

@testset "HatNP on the tent map (decreasing branch)" begin
    # Tent map T(x) = 2x on [0, 1/2], 2 - 2x on [1/2, 1]: (Lf)(y) = (f(y/2) + f(1 - y/2))/2.
    # On the dyadic grid p_k = k/4, L maps each hat φ_j to a function that is piecewise linear
    # on the same grid, so Q[i, j] = (Lφ_j)(p_i) exactly; Lebesgue measure is invariant (L1 = 1).
    D = PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1])
    B = HatNP(4)
    n = length(B)

    # Every node has one preimage on each branch, where |T'| = 2.
    dual = collect(RigorousInvariantMeasures.Dual(B, D))
    @test sort([lab for (lab, _) in dual]) == sort([1:n; 1:n])
    @test all(isequal_interval(interval(2), d) for (_, (_, d)) in dual)

    Q = DiscretizedOperator(B, D)
    p = [(k - 1) / (n - 1) for k = 1:n]
    hat(j, x) = max(0.0, 1 - abs(x - p[j]) * (n - 1))
    expected = [(hat(j, p[i] / 2) + hat(j, 1 - p[i] / 2)) / 2 for i = 1:n, j = 1:n]
    @test all(in_interval(expected[i, j], interval(Q.L[i, j])) for i = 1:n, j = 1:n)
    @test all(in_interval(1.0, x) for x in interval.(Q.L) * ones(n))
end
