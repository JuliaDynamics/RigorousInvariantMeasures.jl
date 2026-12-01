@testset "DFLY coefficients carry their norms" begin

    using RigorousInvariantMeasures
    RIM = RigorousInvariantMeasures

    β = (1 + sqrt(23)) / 2
    D = mod1_dynamic(x -> β * x; full_branch = false)
    c = dfly(VarInterval, L1, D)

    # the non-full-branch constants: A = 2/β and B = 2λ/min|I_i|, the shortest branch
    @test c.A ≈ 2 / β
    @test c.B ≈ 2 / (β - 2)   # dist + 2λ/min h, λ = 1/β, min h = 1 - 2/β
    @test strong_kind(c) === VarInterval
    @test aux_kind(c) === L1

    # it stands in for the pair it replaces
    A, B = c
    @test (A, B) == (c.A, c.B)
    @test length(c) == 2
    @test c[1] == c.A && c[2] == c.B
    @test Tuple(c) == (c.A, c.B)
    @test collect(c) == [c.A, c.B]
    @test_throws BoundsError c[3]
    @test occursin("VarInterval", sprint(show, c))

    # a bare tuple is still accepted and records no convention
    @test strong_kind((0.5, 1.0)) === nothing
    @test aux_kind((0.5, 1.0)) === nothing

    # the same operator has one pair on the interval and a sharper one on the circle, and
    # the a priori bound on the density is read in the norm of the pair it came from
    Bas = Ulam(256)
    circle = DFLYCoefficients(VarCircle, L1, 2 / β, 2 / β)
    @test strong_kind(circle) === VarCircle
    us_int = RIM.invariant_measure_strong_norm_bound(Bas, D; dfly_coefficients = c)
    us_cir = RIM.invariant_measure_strong_norm_bound(Bas, D; dfly_coefficients = circle)
    @test us_int ≈ c.B / (1 - c.A)
    @test us_cir ≈ 2 / (β - 2)
    @test us_cir < us_int

    # the other dfly methods report their own norms
    @test strong_kind(dfly(Lipschitz, L1, mod1_dynamic(x -> 2 * x))) === Lipschitz
    # dfly_inf_der (GMNP Lemma 9.1) on the third iterate of the Lorenz map, as in GMNP
    # Section 9.4: A ≈ 0.922; B contains l = sup |T''/T'^2| off the cut neighbourhoods,
    # which on this map is attained at the cut points (about 29.6) plus 2/min|P_k|
    L3 = (Lorenz() ∘ Lorenz() ∘ Lorenz()).E
    ci = dfly(VarInterval, L1, L3)
    @test 0.92 < ci.A < 0.923
    @test 48.43 < ci.B < 48.44
    # GMNP Theorem 7.2: A = λ(2D + 1), B = D(D + 1); for 2x, λ = 1/2 and D = 0
    lip = dfly(Lipschitz, L1, mod1_dynamic(x -> 2 * x))
    @test lip.A == 0.5 && lip.B == 0.0
    @test strong_kind(dfly(W{1,1}, L1, mod1_dynamic(x -> 2 * x))) === W{1,1}
    @test strong_kind(dfly(VarInterval, L1, RIM.UniformKernelUlamPeriodic(Ulam(64), 3))) ===
          VarInterval

    # a candidate measured beside a pair is measured in the pair's own strong norm
    w = [1.0, 2.0, 2.0, 0.5]
    @test normbound(Ulam(4), something(strong_kind(circle), strong_norm(Ulam(4))), w) ==
          normbound(Ulam(4), VarCircle, w)
    @test normbound(Ulam(4), something(strong_kind(c), strong_norm(Ulam(4))), w) ==
          normbound(Ulam(4), VarInterval, w)

end

@testset "dfly(VarInterval, L1) for non-full branches: Eslami-Góra Proposition 3.1" begin
    i(x) = interval(x)
    # a turning point hanging at 1/2; slope 3/2 on [0, 2/3] and 3 on [2/3, 5/6], [5/6, 1].
    # η = (0, 1/3, 1/3), so A = max(2/3, 1/3 + 1/3, 1/3 + 1/3) = 2/3, where 2λ = 4/3;
    # the branches are linear (M = 0), so B = 2 max η / min|I_i| = 2(1/3)/(1/6) = 4
    D = PwMap([x -> 3x / 2, x -> 1 - 3(x - i(2) / 3), x -> i(1) / 2 + 3(x - i(5) / 6)],
              [i(0), i(2) / 3, i(5) / 6, i(1)], [0 1; 1 0.5; 0.5 1])
    c = dfly(VarInterval, L1, D)
    @test c.A ≈ 2 / 3 && c.A >= 2 / 3
    @test c.B ≈ 4 && c.B >= 4
    # W-shaped, slopes 4, 3, 3, 4, peak 3/4 hanging: A = 1/3 + 1/3, B = 2(1/3)/(1/4)
    W = PwMap([x -> 1 - 4x, x -> 3(x - i(1) / 4), x -> i(3) / 4 - 3(x - i(1) / 2),
               x -> 4(x - i(3) / 4)],
              [i(0), i(1) / 4, i(1) / 2, i(3) / 4, i(1)], [1 0; 0 0.75; 0.75 0; 0 1])
    cw = dfly(VarInterval, L1, W)
    @test cw.A ≈ 2 / 3 && cw.B ≈ 8 / 3
    # with the endpoint images only enclosed (not exactly 0 or 1) every endpoint counts as
    # hanging, and the same map gets A = 1/3 + 2/3 ≥ 1
    Dn = PwMap([x -> 3x / 2, x -> 1 - 3(x - i(2) / 3), x -> i(1) / 2 + 3(x - i(5) / 6)],
               [i(0), i(2) / 3, i(5) / 6, i(1)])
    @test_throws DomainError dfly(VarInterval, L1, Dn)
end

@testset "DFLYCoefficients as a collection; norm kinds" begin
    c = DFLYCoefficients(VarInterval, L1, 0.5, 3.0)
    @test length(c) == 2
    @test firstindex(c) == 1 && lastindex(c) == 2
    @test c[begin] == 0.5 && c[end] == 3.0
    @test collect(c) == [0.5, 3.0]
    @test_throws BoundsError c[3]
    t = RigorousInvariantMeasures.dfly_triple(VarInterval, L1, 2.0, 0.5, 3.0)
    @test_throws ArgumentError collect(t)
    @test_throws ArgumentError t[end]
    @test_throws ArgumentError RigorousInvariantMeasures.dfly_triple(VarInterval, L1, 0.5, 0.5, 3.0)

    @test RigorousInvariantMeasures.order(W{3,1}) == 3
    @test RigorousInvariantMeasures.regularity(W{3,1}) == 1

    # the weights define the norm and the target is a label: equal norms hash alike, so they
    # are one key of a Dict
    for N in (WeightedSobolev, RigorousInvariantMeasures.WeightedCk)
        a = N(2, [0.5, 1.0]; A_target = 0.8)
        b = N(2, [0.5, 1.0])
        d = N(2, [0.25, 1.0])
        @test a == b && hash(a) == hash(b)
        @test a != d
        @test length(Dict(a => 1, b => 2, d => 3)) == 2
        @test_throws ArgumentError N(2, [1.0])
        @test_throws ArgumentError N(2, [1.0, 2.0])
        @test_throws ArgumentError N(2, [-1.0, 1.0])
    end
end
