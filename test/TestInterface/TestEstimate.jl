@testset "Estimator" begin
    using IntervalArithmetic


    function twoxexperiment(n)
        D = mod1_dynamic(x -> 2 * x)
        B = Ulam(32)
        Q = DiscretizedOperator(B, D)
        return B, D, Q
    end

    CGQ, FGQ = RigorousInvariantMeasures.compute_coarse_grid_quantities(twoxexperiment, 64)

    Q = DiscretizedOperator(CGQ.B, CGQ.D)
    norms = powernormbounds(CGQ.B, CGQ.D; Q = Q)

    @test norms == CGQ.norms

    norms_other = RigorousInvariantMeasures.powernormbounds(CGQ.B, CGQ.D, 8, 16; Q = Q)
    @test norms_other == norms

    error, times = one_grid_estimate(CGQ, FGQ)
    @test error == 0.0

    error, times = two_grid_estimate(CGQ, FGQ)
    @test error == 0.0

    # C = RigorousInvariantMeasures.boundnorm(B, P, 10)

    # @test C == [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

end

@testset "Estimator: generic defect coefficients, fine-grid quantities, the extension cap" begin
    using IntervalArithmetic
    D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)

    # the generic (c_s, c_w) = (2(‖L‖ + A), 2B) of Lemma 3.5 of GalatoloEtAl2023, on a basis
    # without its own method
    B = Hat(32)
    c = DFLYCoefficients(Lipschitz, L1, 0.25, 3.0)
    cs, cw = RigorousInvariantMeasures.projection_defect_coefficients(B, D; dfly_coefficients = c,
                                                                     normL = 1.5)
    @test isequal_interval(cs, interval(2) * (interval(1.5) + interval(0.25)))
    @test isequal_interval(cw, interval(6))
    # a pair stated in another strong norm is refused
    @test_throws ArgumentError RigorousInvariantMeasures.projection_defect_coefficients(
        B, D; dfly_coefficients = DFLYCoefficients(VarInterval, L1, 0.25, 3.0), normL = 1.5)

    # compute_fine_grid_quantities records what the separate calls give
    f(n) = (Ulam(n), D, DiscretizedOperator(Ulam(n), D))
    F = RigorousInvariantMeasures.compute_fine_grid_quantities(f, 64)
    B64, _, Q64 = f(64)
    @test F.normQ == opnormbound(B64, L1, Q64)
    w = invariant_vector(B64, Q64)
    @test F.w ≈ w
    @test F.ε₁ ≈ RigorousInvariantMeasures.residualbound(B64, L1, Q64, w)

    # finepowernormbounds throws when max_powers stops the extension before a norm below one
    Bc, Bf = Ulam(64), Ulam(1024)
    coarse = powernormbounds(Bc, D)
    nQ = opnormbound(Bf, L1, DiscretizedOperator(Bf, D))
    @test_throws r"still not below one" finepowernormbounds(Bc, Bf, D, coarse; normQ_fine = nQ,
                                                             max_powers = 2)
    @test finepowernormbounds(Bc, Bf, D, coarse; normQ_fine = nQ)[end] < 1e-8
end
