using RigorousInvariantMeasures
using IntervalArithmetic

@testset "Fourier assembler: Common" begin
    coeff = [0.5; 0.0; 0.5]

    @test evalFourier(coeff, 0.0) == 1.0
    @test real(evalFourier(coeff, 0.5)) == 0.0

    Bc = RigorousInvariantMeasures.FourierAdjoint(128, 1024)
    Bf = RigorousInvariantMeasures.FourierAdjoint(256, 1024)

    @test RigorousInvariantMeasures.is_refinement(Bf, Bc) == true
    @test RigorousInvariantMeasures.is_refinement(Bc, Bf) == false
    @test RigorousInvariantMeasures.integral_covector(Bc) == [1.0; zeros(256)]'
    @test RigorousInvariantMeasures.one_vector(Bc) == [1.0; zeros(256)]

    S = AverageZero(Bc)

    @test length(S) == 256

    (v, state) = iterate(S)

    w = zeros(257)
    w[2] = 1.0
    @test v == w

    (v, state) = iterate(S, state)

    w = zeros(257)
    w[3] = 1.0
    @test v == w


end

@testset "Fourier projection errors" begin
    RIM = RigorousInvariantMeasures
    # per unit of ||f^(s)||_1: (2π)^{-s} (2K^{1-2s}/(2s-1) + (2K+1)(2s/(s-1))^2 (n-K)^{-2s})^{1/2}
    for (K, n, s) in ((64, 256, 2), (16, 64, 4))
        B = FourierAnalytic(FourierPoints(n, Float64), K, W{s,1}(), L2())
        e = (2π)^(-s) * sqrt(2 * float(K)^(1 - 2s) / (2s - 1) + (2K + 1) * (2s / (s - 1))^2 * float(n - K)^(-2s))
        @test e <= RIM.weak_projection_error(B) <= e * (1 + 1e-12)
        @test RIM.aux_normalized_projection_error(B) == RIM.weak_projection_error(B)
        Bj = FourierAdjoint(FourierPoints(n, Float64), K, W{s,1}(), L2())
        @test RIM.weak_projection_error(Bj) == RIM.weak_projection_error(B)
    end
    @test_throws ArgumentError RIM.weak_projection_error(
        FourierAnalytic(FourierPoints(256, Float64), 64, W{1,1}(), L2()),
    )
    @test_throws ArgumentError RIM.weak_projection_error(
        FourierAnalytic(FourierPoints(64, Float64), 64, W{2,1}(), L2()),
    )
    # Cω: the tail 2q^{K+1}/(1-q), q = e^{-2π/10}, decreases in K
    e8 = RIM.weak_projection_error(FourierAdjoint(FourierPoints(64, Float64), 8))
    e16 = RIM.weak_projection_error(FourierAdjoint(FourierPoints(64, Float64), 16))
    q = exp(-2π / 10)
    @test 2q^9 / (1 - q) <= e8 <= 2q^9 / (1 - q) * (1 + 1e-12) && e16 < e8
end

@testset "Fourier bases on a WeightedSobolev given by hand" begin
    RIM = RigorousInvariantMeasures
    a = WeightedSobolev(2, [3.0, 1.0])
    for Bf in (FourierAnalytic(16, 64, a), FourierAdjoint(16, 64, a))
        @test strong_norm(Bf) == a && weak_norm(Bf) == L2 && length(Bf) == 33
        c = DFLYCoefficients(a, L1, 0.5, 2.0)
        # a circle map asserted C^2 is accepted, a map of the interval is not
        Dc = mod1_dynamic(x -> 2x + RIM.sinpi(2x) / 20; circle_smoothness = 3)
        @test RIM.check_dfly_coefficients(Bf, Dc, c) === c
        @test_throws ArgumentError RIM.check_dfly_coefficients(Bf, mod1_dynamic(x -> 2x + RIM.sinpi(2x) / 20), c)
        @test_throws ArgumentError RIM.check_dfly_coefficients(
            Bf, Dc, DFLYCoefficients(WeightedSobolev(2, [2.0, 1.0]), L1, 0.5, 2.0))
    end
    @test_throws ArgumentError FourierAnalytic(16, 64, WeightedSobolev(1, [1.0]))
    @test_throws ArgumentError FourierAdjoint(16, 64, WeightedSobolev(1, [1.0]))
end

@testset "Fourier: norm constants and products of projections" begin
    K = 2
    B = RigorousInvariantMeasures.FourierAnalytic(RigorousInvariantMeasures.FourierPoints(16, Float64), K)
    n = length(B)
    @test n == 5
    @test sprint(show, B) == "FourierAnalytic on 16 points, freq 2, strong=Aη(0.1), weak=L2()"

    # the average-zero subspace is spanned by the n - 1 non-constant modes
    az = collect(RigorousInvariantMeasures.AverageZero(B))
    @test length(az) == n - 1
    @test all(v -> v[1] == 0 && sum(v) == 1, az)

    # ‖v‖_{L¹} ≤ ‖v‖_{L²} on [0, 1]; ‖v‖_{L²} = ‖v̂‖_{ℓ²} ≤ ‖v̂‖_{ℓ¹}; ‖v̂‖_{ℓ¹} ≤ √n ‖v̂‖_{ℓ²};
    # ‖v̂‖_{ℓ∞} ≤ ‖v̂‖_{ℓ²}: checked on random coefficient vectors
    @test RigorousInvariantMeasures.aux_weak_bound(B) == 1
    @test RigorousInvariantMeasures.bound_weak_norm_from_linalg_norm(B) == (1.0, 0.0)
    @test RigorousInvariantMeasures.bound_linalg_norm_L∞_from_weak(B) == 1
    s = RigorousInvariantMeasures.bound_linalg_norm_L1_from_weak(B)
    @test s >= sqrt(n) && s <= sqrt(n) * (1 + 1e-15)
    for _ = 1:20
        c = randn(ComplexF64, n)
        @test sum(abs, c) <= s * sqrt(sum(abs2, c))
    end

    # Aη(0.1): the same Cauchy-Schwarz constant as FourierAdjoint{Cω}, and the tail of the
    # unit ball Σ_{|j|>K} e^{-2πη|j|}
    λ = 4 * big(pi) * big"0.1"
    exact = sqrt(1 + 2 * sum(exp(λ * j) for j = 1:K))
    M = RigorousInvariantMeasures.strong_weak_bound(B)
    @test M >= exact && M <= exact * (1 + 1e-12)
    tail = 2 * sum(exp(-2 * big(pi) * big"0.1" * j) for j = K+1:2000)
    e = RigorousInvariantMeasures.aux_normalized_projection_error(B)
    @test e >= tail && e <= tail * (1 + 1e-12)
    BW = RigorousInvariantMeasures.FourierAnalytic(B.p, K, W{2,1}(), L2())
    MW = RigorousInvariantMeasures.strong_weak_bound(BW)
    @test MW >= 1 + 2π * K + (2π * K)^2 && MW <= (1 + 2π * K + (2π * K)^2) * (1 + 1e-14)

    # products, coefficients in FFT order (0, 1, …, K, -K, …, -1):
    # cos(2πx)² = 1/2 + cos(4πx)/2 lies in the span, so nothing is discarded
    c1 = interval.(ComplexF64[0, 0.5, 0, 0, 0.5])
    c2 = interval.(ComplexF64[0, 0, 0.5, 0.5, 0])
    f = RigorousInvariantMeasures.ProjectedFunction(B, c1, sqrt(interval(0.5)), 0.0)
    g = RigorousInvariantMeasures.ProjectedFunction(B, c2, sqrt(interval(0.5)), 0.0)
    ff = f * f
    @test all(in_interval.(ComplexF64[0.5, 0, 0.25, 0.25, 0], ff.v))
    @test in_interval(0, ff.proj_error)
    # cos(2πx) cos(4πx) = (cos(2πx) + cos(6πx))/2: the modes ±3 are discarded, and their
    # ℓ² norm √2/4 is the L² distance to the kept part
    fg = f * g
    @test all(in_interval.(ComplexF64[0, 0.25, 0, 0, 0.25], fg.v))
    @test in_interval(sqrt(2) / 4, fg.proj_error)
    # ‖fg‖_{L²} = 1/2 ≤ ‖f̂‖_{ℓ¹} ‖g‖_{L²} = 1/√2
    @test sup(fg.weak_dual_bound) >= 0.5
    @test in_interval(sqrt(0.5), fg.weak_dual_bound)
    # an input error is carried: ‖f̂‖_{ℓ¹} times the other's projection error
    g1 = RigorousInvariantMeasures.ProjectedFunction(B, c2, sqrt(interval(0.5)), 0.01)
    @test inf((f * g1).proj_error) >= sqrt(2) / 4 + 0.01 - 1e-15
    BK3 = RigorousInvariantMeasures.FourierAnalytic(B.p, 3)
    h = RigorousInvariantMeasures.ProjectedFunction(BK3, interval.(zeros(ComplexF64, 7)), 0.0, 0.0)
    @test_throws AssertionError f * h
end
