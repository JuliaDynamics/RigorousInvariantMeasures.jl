@testset "Abstract Convergence Rates" begin
    ρ, v = RigorousInvariantMeasures.eig_costants_small_matrix([2 0; 0 1])
    @test in_interval(2, ρ)

    D = mod1_dynamic(x -> 2 * x)
    B = Ulam(1024)
    Q = DiscretizedOperator(B, D)
    norms = powernormbounds(B, D, Q = Q)
    normsL1, normsBV = convergencerateabstract(B, D, norms)
    # the default pair is basis_dfly(B, D); passing it gives the same bounds, and a pair with a
    # larger B gives bounds that are not smaller
    c = basis_dfly(B, D)
    @test convergencerateabstract(B, D, norms; dfly_coefficients = c) == (normsL1, normsBV)
    worse = RigorousInvariantMeasures.DFLYCoefficients(VarInterval, L1, c.A, c.B + 1)
    w1, w2 = convergencerateabstract(B, D, norms; dfly_coefficients = worse)
    @test all(w1 .>= normsL1) && all(w2 .>= normsBV) && any(w2 .> normsBV)
    @test normsL1[1:10] == [ones(9); 0.0]
    @test normsBV[1:9] == [0.5^i for i = 1:9]

end
