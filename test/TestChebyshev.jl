using RigorousInvariantMeasures
using IntervalArithmetic
using LinearAlgebra: eigvals

# The alias used throughout for the names that are not exported. It was assigned inside three of
# the testsets below, so the `RIM._verification_succeeded` of the Lebesgue Gram testset, which
# comes before all three, resolved to nothing; the testset had been aborting earlier, on the
# `verified_cholesky` of BallArithmetic 0.3, so the error was never reached.
const RIM = RigorousInvariantMeasures

@testset "chebtransform recovers known Chebyshev coefficients" begin
    # This used to be `all_true = true; @test all_true` with the real comparison
    # commented out, which is how a factor-of-2(N-1) normalization error in
    # `chebtransform` survived: it divided by n on top of interval_fft's own
    # 1/(2n).  Ground truth here is a polynomial with known coefficients.
    ext = Base.get_extension(RigorousInvariantMeasures, :FFTWExt)

    for k in (8, 16)
        B = RigorousInvariantMeasures.Chebyshev(k, 2)
        N = length(B)
        t = 2 .* mid.(B.p) .- 1                       # Chebyshev points in [-1,1]

        # f = 3*T_0 - 2*T_1 + 5*T_4
        f(x) = 3 - 2 * x + 5 * cos(4 * acos(clamp(x, -1, 1)))
        w = [interval(f(tt)) for tt in t]

        expected = zeros(N)
        expected[1], expected[2], expected[5] = 3, -2, 5

        got = ext.chebtransform(w)
        @test all(in_interval(expected[i], got[i]) for i = 1:N)
        @test maximum(abs.(mid.(got) .- expected)) < 1e-13
    end
end

@testset "Chebyshev assembler preserves the integral covector" begin
    # The transfer operator satisfies ∫Lf = ∫f, so the integral covector is a
    # left eigenvector of eigenvalue 1.  With the old normalization the
    # eigenvalue came out as 1/(2(N-1)) instead, which is what flagged the bug.
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    for k in (8, 16)
        B = RigorousInvariantMeasures.Chebyshev(k, 3)
        Q = mid.(assemble(B, D; ϵ = 1e-13, max_iter = 100))
        v = vec(mid.(collect(integral_covector(B))))
        @test maximum(abs.(transpose(Q) * v .- v)) < 1e-2
    end
end

@testset "Chebyshev assemble agrees with the Clenshaw evaluation it replaces" begin
    # `assemble` sweeps all degrees at once via T_m(t) = Re(z^m), z on the unit
    # circle, instead of one Clenshaw pass per (basis function, node). Pin it to
    # the definitional loop built on `evalChebyshev`, i.e. on
    # `eval_Clenshaw_BackwardFirst` (Ledoux–Moroz, MACIS 2019, Algorithm 2).
    ext = Base.get_extension(RigorousInvariantMeasures, :FFTWExt)

    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    B = Chebyshev(64, 3)
    n = length(B.p)

    M_naive = zeros(Interval{Float64}, (n, n))
    x, labels, x′ = RigorousInvariantMeasures.Dual(B, D; ϵ = 1e-13, max_iter = 100)
    for i = 1:n
        ϕ = B[i]
        w = zeros(Interval{Float64}, n)
        for j = 1:length(x)
            w[labels[j]] += ϕ(x[j]) / abs(x′[j])
        end
        M_naive[:, i] = ext.chebtransform(w)
    end

    M_fast = RigorousInvariantMeasures.assemble(B, D; ϵ = 1e-13, max_iter = 100)

    @test size(M_fast) == size(M_naive)
    @test all(
        !isempty_interval(intersect_interval(a, b)) for (a, b) in zip(M_naive, M_fast)
    )
    # The unit-circle sweep accumulates ~log2(n) ulps, so it must come out no
    # looser than the Clenshaw path it replaces.
    @test maximum(radius.(M_fast)) <= maximum(radius.(M_naive))
end

@testset "Chebyshev Gram matrix" begin
    using LinearAlgebra
    # Selective import: a bare `using BallArithmetic` leaks `mid`/`sup` into
    # Main and shadows IntervalArithmetic's for every later test file.
    using BallArithmetic: BallMatrix, upper_bound_L2_opnorm

    B = Chebyshev(16, 3)
    n = length(B)
    G = gram_matrix(B)
    Gi = inv_gram_matrix(B)

    # G = diag(1, 1/2, ..., 1/2) for the arcsine probability measure.
    @test G isa Diagonal
    @test in_interval(1, G[1, 1])
    @test all(in_interval(1 // 2, G[i, i]) for i = 2:n)
    @test all(in_interval(i == j ? 1 : 0, (G*Gi)[i, j]) for i = 1:n, j = 1:n)

    S = gram_sqrt(B)
    Si = inv_gram_sqrt(B)
    @test all(!isempty_interval(intersect_interval((S*S)[i, i], G[i, i])) for i = 1:n)
    @test all(in_interval(1, (S*Si)[i, i]) for i = 1:n)

    # Independent check of the Gram values: <f,f>_mu against Gauss-Chebyshev
    # quadrature, which is exact for the arcsine measure up to node count.
    c = [1 / (i + 1) for i = 1:n]
    N = 4096
    nodes = [cos((2k - 1) * pi / (2N)) for k = 1:N]
    fvals = [sum(c[i] * cos((i - 1) * acos(t)) for i = 1:n) for t in nodes]
    quad = sum(abs2, fvals) / N
    gram_val = sum(c[i]^2 * mid(G[i, i]) for i = 1:n)
    @test isapprox(quad, gram_val; rtol = 1e-12)

    # The reason for this weight: the similarity carrying an ell^2 operator
    # bound to the L^2(mu) one is diagonal, so BallArithmetic applies directly.
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    Q = RigorousInvariantMeasures.assemble(B, D; ϵ = 1e-13, max_iter = 100)
    conj_Q = S * Q * Si
    bound = upper_bound_L2_opnorm(BallMatrix(conj_Q))
    @test isfinite(bound)
    @test bound > 0
end

@testset "Lebesgue Gram matrix, inverse and average-zero restriction" begin
    using LinearAlgebra
    using BallArithmetic: BallMatrix

    B = Chebyshev(16, 3)
    n = length(B)

    GL = gram_matrix(B; measure = :lebesgue)
    @test in_interval(1, GL[1, 1])              # ∫ 1 dx
    @test in_interval(1 // 3, GL[2, 2])         # ∫ (2x-1)^2 dx
    # entries with (i-1)+(j-1) odd vanish
    @test all(in_interval(0, GL[i, j]) for i = 1:n, j = 1:n if isodd(i + j))

    # The identity the restriction rests on: the integral covector is the first
    # column of the Lebesgue Gram matrix, because T_0 = 1.
    v = collect(integral_covector(B))
    @test all(!isempty_interval(intersect_interval(v[i], GL[i, 1])) for i = 1:n)

    GLi = inv_gram_matrix(B; measure = :lebesgue)
    P = GL * GLi
    @test all(in_interval(i == j ? 1 : 0, P[i, j]) for i = 1:n, j = 1:n)

    c_leb, C_n = l2_measure_conversion_bounds(B)
    @test c_leb >= sqrt(pi / 2)                 # uniform direction
    @test C_n > 1                               # finite-dimensional direction
    @test C_n < 2 * sqrt(n)

    # Restriction: (n-1)x(n-1) block, and the spectral radius must be stable in n
    # (it is the second eigenvalue of the transfer operator).
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    ρs = Float64[]
    # Degrees must be powers of two: the Chebyshev transform FFTs a mirrored
    # sequence of length 2k, and the certified FFT error estimate only holds for
    # power-of-two lengths. This loop used to run k = 12, 24 (lengths 24, 48),
    # which merely warned and left the enclosure unjustified.
    for k in (16, 32)
        Bk = Chebyshev(k, 3)
        Q = DiscretizedOperator(Bk, D; ϵ = 1e-13, max_iter = 100)
        # the restriction is of the full operator L + e w; Q.L is refused
        @test_throws ArgumentError gram_restrict_to_average_zero(Bk, BallMatrix(Q.L))
        blk, chol = gram_restrict_to_average_zero(Bk, operator_ballmatrix(Q))
        @test RIM._verification_succeeded(chol)
        @test size(blk.c) == (length(Bk) - 1, length(Bk) - 1)
        @test maximum(blk.r) < 1e-10
        push!(ρs, maximum(abs.(eigvals(blk.c))))
    end
    @test abs(ρs[1] - ρs[2]) < 1e-5             # converged second eigenvalue
    @test ρs[1] < 1                             # spectral gap on average-zero
end

@testset "Chebyshev norm parameterization" begin

    # Default is W^{k,1} strong / L2 weak, as for FourierAnalytic.
    B = Chebyshev(16, 3)
    @test typeof(strong_norm(B)) == W{3,1}
    @test weak_norm(B) == L2
    @test aux_norm(B) == L1

    # The Taylor-Crush C1 path is untouched.
    @test weak_norm(Chebyshev(16, 3, C1)) == C1
    @test length(Chebyshev(16, 3)) == length(Chebyshev(16, 3, C1))

    # The L2 projection error comes from the W^{k,1} coefficient decay via
    # Theorems 3.12/3.13; since dx is a probability measure ||.||_L2 <= ||.||_inf
    # with constant 1, so it coincides with the aux (C0) bound.
    for n in (16, 32)
        Bn = Chebyshev(n, 3)
        @test RIM.weak_projection_error(Bn) == RIM.aux_normalized_projection_error(Bn)
    end

    # ...and it decays like n^{-ν} with ν = k - 1 = 2: refining by 2 gains about 4.
    e16 = RIM.weak_projection_error(Chebyshev(16, 3))
    e32 = RIM.weak_projection_error(Chebyshev(32, 3))
    @test 3 < e16 / e32 < 6

    # per unit of ||f^(k)||_1: Trefethen (7.5) at ν = k - 1 on the degree n = length - 1
    # interpolant, with Var on [-1,1] equal to 2^{-ν} times Var on [0,1]
    for (len, k) in ((16, 3), (64, 4))
        B = Chebyshev(len, k)
        n, ν = length(B) - 1, k - 1
        exact = 4 * 2.0^(-ν) / (π * ν * prod(n - i for i = 0:ν-1))
        @test exact <= RIM.aux_normalized_projection_error(B) <= exact * (1 + 1e-12)
    end
    # C1 adds Theorem 3.14 of Nisoli & Taylor-Crush at ν = k - 1, which needs ν > 2
    @test_throws ArgumentError RIM.weak_projection_error(Chebyshev(16, 3, C1))
    let B = Chebyshev(64, 4, C1), n = length(B) - 1, ν = 3
        d = 2 * 4 * (n + 1) * 2.0^(-ν) / (n * (ν - 2) * π * prod(n - i for i = 2:ν-1))
        e = RIM.aux_normalized_projection_error(B) + d
        @test e <= RIM.weak_projection_error(B) <= e * (1 + 1e-12)
    end

    @test RIM.aux_weak_bound(Chebyshev(16, 3)) == 1.0
    @test RIM.aux_weak_bound(Chebyshev(16, 3, C1)) == 1.0
    @test RIM.bound_weak_norm_from_linalg_norm(Chebyshev(16, 3)) == (1.0, 0.0)
    @test RIM.weak_by_strong_and_aux_bound(Chebyshev(16, 3)) == (1.0, 0.0)

    # All interface constants finite and positive for every weak norm.
    for Bx in (Chebyshev(16, 3), Chebyshev(16, 4, C1))
        for g in (RIM.weak_projection_error, RIM.aux_normalized_projection_error,
                  RIM.strong_weak_bound, RIM.bound_linalg_norm_L1_from_weak,
                  RIM.bound_linalg_norm_L∞_from_weak)
            v = g(Bx)
            @test isfinite(v) && v > 0
        end
    end
end

@testset "Bernstein ellipses" begin

    # bernstein_parameter inverts bernstein_point exactly.
    for ρ in (1.1, 1.3, 2.0, 4.0), θ in (0.0, 0.137, 0.25, 0.5, 0.9)
        z = bernstein_point(interval(ρ), interval(θ))
        @test in_interval(ρ, bernstein_parameter(z))
    end

    # [-1,1] is the degenerate ellipse ρ = 1.
    for x in (-1.0, -0.4, 0.0, 0.7, 1.0)
        @test in_interval(1, bernstein_parameter(complex(interval(x), interval(0.0))))
    end

    # Ground truth: the Chebyshev polynomials map E_ρ onto E_{ρ^m}.
    T2(z) = 2z^2 - 1
    T3(z) = 4z^3 - 3z
    for ρ in (1.2, 1.5, 2.0), (m, f) in ((2, T2), (3, T3))
        got = bernstein_expansion(f, ρ; n = 2048)
        @test got <= ρ^m + 1e-12          # it is a rigorous LOWER bound
        @test got > 0.95 * ρ^m            # ...and a tight one
    end

    # The gap is pure discretization: refining by 4 should shrink it ~4x or more.
    gaps = [2.25 - bernstein_expansion(T2, 1.5; n = n) for n in (256, 1024, 4096)]
    @test all(gaps .> 0)
    @test gaps[2] < gaps[1] / 3
    @test gaps[3] < gaps[2] / 3

    # Expansion test: T_2 expands every ellipse, the identity expands none.
    for ρ in (1.2, 2.0)
        expands, ρ_img = expands_bernstein_ellipse(T2, ρ; n = 2048)
        @test expands
        @test ρ_img > ρ
        @test !first(expands_bernstein_ellipse(identity, ρ; n = 256))
    end

    # The [0,1] -> [-1,1] conjugation: x -> 2x mod 1 becomes t -> 2t+1 on the
    # first branch, and doubling the angle doubles the ellipse parameter.
    f01 = x -> 2 * x
    @test to_symmetric_interval(f01)(interval(0.0)) == interval(1.0)

    # Eρ basis: geometric projection error, decaying like ρ^{-n}.
    for ρ in (1.5, 2.0)
        B16, B32 = Chebyshev(16, Eρ(ρ)), Chebyshev(32, Eρ(ρ))
        @test typeof(strong_norm(B16)) == Eρ
        # B = 0 in the analytic DFLY, so the auxiliary norm is multiplied by zero
        # and the weak norm is free to be the one the approximation error uses.
        @test weak_norm(B16) == L2
        @test aux_norm(B16) == L1
        e16 = RIM.weak_projection_error(B16)
        e32 = RIM.weak_projection_error(B32)
        @test 0 < e32 < e16
        @test isapprox(e16 / e32, ρ^(length(B32) - length(B16)); rtol = 1e-8)
        @test RIM.weak_by_strong_and_aux_bound(B16) == (1.0, 0.0)
        @test isfinite(RIM.strong_weak_bound(B16))
    end
end

@testset "L2(dμ) weak norm with L1(dμ) auxiliary" begin

    Bμ = Chebyshev(16, 3, L2μ)
    @test weak_norm(Bμ) == L2μ
    @test aux_norm(Bμ) == L1μ           # both against μ
    @test aux_norm(Chebyshev(16, 3)) == L1

    # Matching the measures makes aux_weak_bound a plain Cauchy-Schwarz 1;
    # pairing L1(dx) with L2(dμ) instead would cost π/(2√2).
    @test RIM.aux_weak_bound(Bμ) == 1.0

    # Parseval constants: no conversion factor, unlike the Lebesgue weak norm,
    # which pays C_n for the same quantities.
    n = length(Bμ)
    @test RIM.bound_linalg_norm_L1_from_weak(Bμ) ≈ sqrt(2n) rtol = 1e-12
    @test RIM.bound_linalg_norm_L∞_from_weak(Bμ) ≈ sqrt(2) rtol = 1e-12
    @test RIM.bound_linalg_norm_L1_from_weak(Bμ) <
          RIM.bound_linalg_norm_L1_from_weak(Chebyshev(16, 3))
    @test RIM.bound_weak_norm_from_linalg_norm(Bμ) == (1.0, 0.0)
    @test RIM.weak_by_strong_and_aux_bound(Bμ) == (1.0, 0.0)

    # μ is a probability measure, so the sup-norm projection bound carries over
    # unchanged: same number as for L2(dx).
    @test RIM.weak_projection_error(Bμ) == RIM.weak_projection_error(Chebyshev(16, 3))

    # The analytic basis: geometric projection error under either weak norm.
    BE = Chebyshev(16, Eρ(1.5))
    @test weak_norm(BE) == L2
    @test isfinite(RIM.weak_projection_error(BE)) && RIM.weak_projection_error(BE) > 0
end

@testset "Chebyshev(n, a::WeightedSobolev): weights and constants given by hand" begin
    a = WeightedSobolev(2, [3.0, 1.0])
    B = Chebyshev(32, a)
    @test strong_norm(B) == a && weak_norm(B) == L2 && length(B) == 33
    @test weak_norm(Chebyshev(32, a; weak = C1)) == C1
    @test_throws ArgumentError Chebyshev(32, WeightedSobolev(1, [1.0]))

    # constants in the basis's norm are accepted, and enter as B/(1 - A)
    D = mod1_dynamic(x -> 2x + 0.5x * (1 - x))
    c = DFLYCoefficients(a, L1, 0.5, 2.0)
    @test RIM.check_dfly_coefficients(B, D, c) === c
    @test RIM.invariant_measure_strong_norm_bound(B, D; dfly_coefficients = c) >= 4.0
    # constants stated in another norm are refused
    @test_throws ArgumentError RIM.check_dfly_coefficients(
        B, D, DFLYCoefficients(WeightedSobolev(2, [2.0, 1.0]), L1, 0.5, 2.0))
    @test_throws ArgumentError RIM.check_dfly_coefficients(
        B, D, DFLYCoefficients(W{2,1}, L1, 0.5, 2.0))
end

@testset "Chebyshev on the tent map: spectrum on polynomials" begin
    # (Lf)(y) = (f(y/2) + f(1 - y/2))/2 maps polynomials of degree ≤ m to themselves, with
    # leading coefficient of y^k sent to (1 + (-1)^k)/2^{k+1} times itself. So L restricted to
    # degree ≤ m is triangular with eigenvalues 1, 0, 1/4, 0, 1/16, ... (2^{-k} for k even, 0 for
    # k odd), and the Chebyshev discretization, exact on polynomials of degree ≤ m, has them too.
    # The tent map has a decreasing branch, which exercises the decreasing case of the dual.
    D = PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1])
    B = RigorousInvariantMeasures.Chebyshev(16, 3)
    Q = mid.(assemble(B, D; ϵ = 1e-13, max_iter = 100))
    λ = sort(abs.(eigvals(Q)); rev = true)
    @test λ[1] ≈ 1 atol = 1e-10
    @test λ[2] ≈ 1 / 4 atol = 1e-10
    @test λ[3] ≈ 1 / 16 atol = 1e-10
    v = vec(mid.(collect(integral_covector(B))))
    @test maximum(abs.(transpose(Q) * v .- v)) < 1e-10
end

@testset "Chebyshev sup norms enclose the true value" begin
    # f = T_0 - 2T_1 + T_2 on [-1, 1], i.e. 2t² - 2t on t = 2x - 1: sup |f| = 4 at t = -1, and
    # f' = 4t - 2, sup |f'| = 6 at t = -1; in the variable x ∈ [0, 1] the derivative doubles.
    B = RigorousInvariantMeasures.Chebyshev(8, 2)
    v = zeros(Interval{Float64}, length(B))
    v[1], v[2], v[3] = interval(1), interval(-2), interval(1)
    @test in_interval(4.0, RIM.infnormoffunction(B, v))
    @test in_interval(12.0, RIM.infnormofderivative(B, v))
end

@testset "certify_spectral_gap_discretized on the tent map" begin
    # Spectrum of the Chebyshev discretization: 1, 1/4, 1/16, ... and zeros (testset above), so
    # the certified contour lies between 1/4 and 1 and the certified gap below 3/4.
    D = PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1])
    B = RigorousInvariantMeasures.Chebyshev(16, 3)
    Q = DiscretizedOperator(B, D)
    for radius in (:geometric, :arithmetic, 0.4)
        c = certify_spectral_gap_discretized(B, Q; radius)
        @test 1 / 4 < c.ρ < 1
        @test 0 < c.spectral_gap <= 1 - c.ρ
        @test c.spectral_gap < 3 / 4
        @test isfinite(c.M_inf)
        @test isfinite(c.projector_error)
        @test c.α < 1
    end
    # the default is the geometric mean of the estimate λ̃₂ ≈ 1/4 and 1, i.e. ρ ≈ 1/2
    @test certify_spectral_gap_discretized(B, Q).ρ ≈ 1 / 2 atol = 1e-12
    @test_throws ArgumentError certify_spectral_gap_discretized(B, Q; radius = 1.5)
    @test_throws ArgumentError certify_spectral_gap_discretized(B, Q; radius = 0.2)
    @test_throws ArgumentError certify_spectral_gap_discretized(B, Q; radius = :median)
end

@testset "Chebyshev assemble encloses the operator at the true preimages" begin
    # Regression, 2026-11-30: `assemble` evaluated the basis at interval(mid(2x - 1)),
    # dropping the radius of each preimage enclosure x, and on this map at n = 512 left
    # 110849 of 263169 entries outside their intervals, by up to 2.2e-12. The reference
    # is computed independently in BigFloat: preimages by bisection, then the Chebyshev
    # interpolation coefficients of L T_{i-1} from its values at the Chebyshev points.
    f(x) = 4x + 0.01 * RIM.sinpi(8x)
    setprecision(BigFloat, 128) do
        c = big(0.01)   # the Float64 constant the map above uses
        fb(x) = 4x + c * sin(big(pi) * mod(8x, 2))
        fbp(x) = 4 + 8c * big(pi) * cos(big(pi) * mod(8x, 2))
        function preimage(target)
            lo, hi = big(0.0), big(1.0)
            for _ = 1:130
                m = (lo + hi) / 2
                fb(m) < target ? (lo = m) : (hi = m)
            end
            return (lo + hi) / 2
        end
        for n in (64, 512)
            B = Chebyshev(n, 3)
            N = length(B.p)
            Q = RIM.assemble(B, mod1_dynamic(f); ϵ = 1e-13, max_iter = 100)
            p = [(1 - cos((l - 1) * big(pi) / n)) / 2 for l = 1:N]
            W = zeros(BigFloat, N, N)
            for l = 1:N, j = 0:3
                y = preimage(j + p[l])
                θ = acos(clamp(2y - 1, -1, 1))
                for i = 1:N
                    W[l, i] += cos((i - 1) * θ) / fbp(y)
                end
            end
            Cm = [(2 / big(n)) * cos(m * k * big(pi) / n) *
                  ((k == 0 || k == n) ? big(0.5) : big(1)) * ((m == 0 || m == n) ? big(0.5) : big(1))
                  for m = 0:n, k = 0:n]
            Qt = Cm * W[end:-1:1, :]   # row l = n - k + 1 holds the value at cos(kπ/n)
            @test all(big(inf(Q[a, b])) <= Qt[a, b] <= big(sup(Q[a, b])) for a = 1:N, b = 1:N)
        end
    end
end

@testset "C1 norm from the ℓ¹ norm of the Chebyshev coefficients" begin
    # f = T_d(2x - 1) has ‖ĉ‖_{ℓ¹} = 1 and ‖f‖_{C¹} = |f(1)| + |f'(1)| = 1 + 2d², since
    # T_d(1) = 1 and T_d'(1) = d², the maximum of |T_d'| on [-1, 1]. Until 2026-11-30 the
    # constant was 1 + 2(d - 1)², below this norm.
    for n in (8, 16, 64)
        B = Chebyshev(n, 3, C1)
        d = length(B) - 1
        cf = zeros(length(B)); cf[end] = 1
        fp1 = RIM.evalChebyshevDerivative(cf, interval(1))   # f'(1), enclosed
        @test in_interval(2d^2, fp1)
        W₁, W₂ = RIM.bound_weak_norm_from_linalg_norm(B)
        @test W₂ == 0.0
        @test W₁ >= 1 + sup(fp1)
    end
end

@testset "restrict_to_average_zero(::Chebyshev) refers to gram_restrict_to_average_zero" begin
    # Until 2026-11-30 it returned (I - P₁)·BM with P₁ a Float64 Schur projector when no
    # certification was passed, and `norms_of_powers(B, L2, m, Q, f)` took that path on
    # `Q.L`, without the integral correction e·w of the operator. Then it required the
    # projector error of certify_spectral_gap_discretized, which is now in the Gram coordinates; it throws.
    using BallArithmetic: BallMatrix
    B = Chebyshev(16, 3)
    Q = DiscretizedOperator(B, mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x)))
    BM = BallMatrix(Q.L)
    @test_throws r"gram_restrict_to_average_zero" RIM.restrict_to_average_zero(B, BM, nothing)
    @test_throws r"gram_restrict_to_average_zero" RIM.norms_of_powers(B, L2, 3, Q, Float64[])
end

@testset "l2_measure_conversion_bounds below the closed form" begin
    # Białas-Cieź and Sroka, Math. Inequal. Appl. 22 (2019) 261–274, Theorem 1, eq. (10), with
    # q = 2, α = 0, β = -1/2, moved to [0, 1] by t = 2x - 1: for degree d,
    # C_n ≤ √((4/π)(2d+1)(1 + 1/(2d))^{2d}). Evaluated in interval arithmetic and compared by sup.
    for n in (4, 8, 16, 32)
        B = RigorousInvariantMeasures.Chebyshev(n, 3)
        d = length(B) - 1
        _, C_n = RIM.l2_measure_conversion_bounds(B)
        D = interval(d)
        bound = sqrt(4 / interval(π) * (2D + 1) * (1 + 1 / (2D))^(2d))
        @test C_n <= inf(bound)
    end
end

# ---------------------------------------------------------------------------------------------
# Coverage of src/Basis/Chebyshev.jl, 2026-12-01. Helpers for exact references: T_k(2x - 1) as
# a polynomial in x with Rational{BigInt} coefficients (ascending powers), so that integrals over
# [0, 1] are exact and do not go through the Gram formula of the source.
# ---------------------------------------------------------------------------------------------
using LinearAlgebra
using Random

function _cheb01_monomials(d)
    P = Vector{Vector{Rational{BigInt}}}(undef, d + 1)
    P[1] = Rational{BigInt}[1]
    d >= 1 && (P[2] = Rational{BigInt}[-1, 2])
    for k = 2:d
        a, b = P[k], P[k-1]
        p = zeros(Rational{BigInt}, k + 1)
        for (i, c) in enumerate(a)           # 2(2x - 1) a(x)
            p[i] += -2c
            p[i+1] += 4c
        end
        for (i, c) in enumerate(b)
            p[i] -= c
        end
        P[k+1] = p
    end
    return P
end
# ∫_0^1 p q dx for ascending coefficient vectors
_int01_product(p, q) =
    sum(p[i] * q[j] // (i + j - 1) for i in eachindex(p), j in eachindex(q))

@testset "Chebyshev(p, Eρ) and show" begin
    p = RIM.ChebPoints(16, Float64)
    B1, B2 = Chebyshev(p, Eρ(1.5)), Chebyshev(16, Eρ(1.5))
    @test typeof(B1) == typeof(B2)
    @test all(isequal_interval(a, b) for (a, b) in zip(B1.p, B2.p))
    @test B1.strong.ρ == 1.5 && B1.k == 0 && weak_norm(B1) == L2
    @test sprint(show, Chebyshev(16, 3)) == "Chebyshev basis on 17 points, highest degree 16"
end

@testset "eval_Clenshaw_BackwardFirst encloses the Chebyshev series" begin
    # checked against T_k(cos θ) = cos kθ in BigFloat, at every point of the argument
    setprecision(BigFloat, 256) do
        c = [1 / (k + 1)^2 * (-1)^k for k = 0:12]
        for (lo, hi) in ((0.31, 0.31), (0.2, 0.4), (-1.0, -0.9))
            I = RIM.eval_Clenshaw_BackwardFirst(c, interval(lo, hi))
            for t in range(big(lo), big(hi); length = 21)
                val = sum(c[k+1] * cos(k * acos(t)) for k = 0:12)
                @test inf(I) <= val <= sup(I)
            end
        end
    end
end

@testset "weak_by_strong_and_aux_bound(::Chebyshev{S, C1})" begin
    # k = 1: ‖f‖_{C¹} ≤ (1 + 2n²)‖f‖_{W^{1,1}}; f = T_d(2x - 1) attains Markov's ‖f'‖_∞ = 2d²‖f‖_∞,
    # so ‖f‖_{C¹} = 1 + 2d², while ‖f‖_{W^{1,1}} = ‖f‖_{L¹} + Var f = ‖f‖_{L¹} + 2d ≥ 2d.
    for n in (4, 16)
        B = Chebyshev(n, 1, C1)
        d = length(B) - 1
        S₁, S₂ = RIM.weak_by_strong_and_aux_bound(B)
        @test S₂ == 0.0
        @test S₁ == 1 + 2d^2                       # exact in Float64 at these sizes
        @test (1 + 2d^2) <= S₁ * (1 + 2d)          # ‖T_d‖_{L¹} ≤ 1
    end
    # k ≥ 2: S₁ = 2, from ‖f‖_∞ ≤ ‖f‖_{L¹} + ‖f'‖_{L¹} and ‖f'‖_∞ ≤ ‖f'‖_{L¹} + ‖f''‖_{L¹}
    @test RIM.weak_by_strong_and_aux_bound(Chebyshev(16, 3, C1)) == (2.0, 0.0)
end

@testset "is_refinement(::Chebyshev, ::Chebyshev) is nesting of the points" begin
    for nf in (8, 12, 16, 32), nc in (4, 6, 8, 16, 32)
        Bf, Bc = Chebyshev(nf, 3), Chebyshev(nc, 3)
        pf, pc = mid.(Bf.p), mid.(Bc.p)
        nested = all(any(abs(x - y) < 1e-14 for y in pf) for x in pc)
        @test RIM.is_refinement(Bf, Bc) == nested
    end
end

@testset "AverageZero(::Chebyshev) and is_integral_preserving" begin
    B = Chebyshev(16, 3)
    n = length(B)
    w = integral_covector(B)
    # ∫_0^1 T_2(2x - 1) dx = -1/3: the integral covector is not e₁, so the basis is not
    # integral preserving and the average-zero vectors carry a correction in the first entry.
    @test in_interval(-1 // 3, w[3])
    @test !is_integral_preserving(B)
    S = collect(AverageZero(B))
    @test length(AverageZero(B)) == n - 1 == length(S)
    @test all(in_interval(0, sum(w[i] * v[i] for i = 1:n)) for v in S)
    @test all(abs(mid(sum(w[i] * v[i] for i = 1:n))) < 1e-15 for v in S)
    @test rank(reduce(hcat, S)) == n - 1
end

@testset "Dual(::Chebyshev, D): labels, preimages and derivatives" begin
    # the tent map: two preimages of each of the n nodes, with |T'| = 2 on both branches
    B = Chebyshev(8, 3)
    x, lab, xp = RIM.Dual(B, PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1]); ϵ = 1e-13, max_iter = 100)
    @test length(x) == length(lab) == length(xp) == 2 * length(B)
    @test sort(lab) == sort(repeat(1:length(B), 2))
    @test all(in_interval(2, abs(d)) for d in xp)
    @test any(in_interval(-2, d) for d in xp)
end

@testset "C1 norm bounds: normbound, opnormbound, NormCacher{C1}" begin
    B = Chebyshev(8, 3, C1)
    n = length(B)
    d = n - 1
    # f = T_d(2x - 1): ‖f‖_∞ = 1 and ‖f'‖_∞ = 2d², at x = 1
    v = zeros(n); v[end] = 1
    nb = RIM.normbound(B, C1, v)
    @test 1 + 2d^2 <= nb <= (1 + 2d^2) * 1.01
    @test RIM.opnormbound(B, C1, v) == nb
    # integral covector: its dual norm on (span B, C¹) is sup |∫f|/‖f‖_{C¹} = 1, at f = 1
    w = integral_covector(B)
    @test RIM.opnormbound(B, C1, w) >= 1

    # the matrix bound rests on ‖c‖_{ℓ¹} ≤ log(n + 1)‖f‖_{C¹}; check it and the operator
    # inequality on random coefficient vectors, with ‖Mc‖_{C¹} sampled on a grid (a lower estimate)
    rng = Random.MersenneTwister(7)
    M = randn(rng, n, n) ./ (1:n)'
    opM = RIM.opnormbound(B, C1, M)
    xs = range(0, 1; length = 401)
    sampled_C1(c) = maximum(abs(sum(c[k] * cos((k - 1) * acos(2x - 1)) for k in eachindex(c))) for x in xs) +
                    maximum(abs(mid(RIM.evalChebyshevDerivative(c, interval(x)))) for x in xs)
    for _ = 1:3
        c = randn(rng, n) ./ (1:n) .^ 2
        nc = RIM.normbound(B, C1, c)
        @test sum(abs, c) <= log(n + 1) * nc
        @test sampled_C1(M * c) <= opM * nc
    end
    @test RIM.opnormbound(B, C1, Matrix(1.0I, n, n)) >= nb   # ‖T_d‖ / ‖T_d‖ with log factor ≥ 1

    # NormCacher{C1} accumulates the same column maximum and applies the same log factor
    C = RIM.NormCacher{C1}(B, n)
    for j = 1:n
        RIM.add_column!(C, M[:, j], 0.0)
    end
    @test RIM.get_norm(C) == opM
    Cε = RIM.NormCacher{C1}(B, n)
    for j = 1:n
        RIM.add_column!(Cε, M[:, j], 1e-3)
    end
    @test RIM.get_norm(Cε) >= opM + 1e-3 * log(n + 1)
end

@testset "invalid measure and verification-flag errors" begin
    B = Chebyshev(8, 3)
    @test_throws ArgumentError gram_matrix(B; measure = :legendre)
    @test_throws ArgumentError inv_gram_matrix(B; measure = :legendre)
    @test RIM._verification_succeeded((certified = true,))
    @test !RIM._verification_succeeded((success = false,))
    @test_throws ErrorException RIM._verification_succeeded((ok = true,))
end

@testset "Eρ and L2μ constants against T_d" begin
    for ρ in (1.5, 2.0), n in (8, 16)
        p = RIM.ChebPoints(n, Float64)
        BL, Bμ = Chebyshev(p, Eρ(ρ)), Chebyshev(p, 0, Eρ(ρ), L2μ())
        d = length(BL) - 1
        closed = 4 * ρ^(-d) / (ρ - 1)                 # Trefethen (8.3)
        for e in (RIM.aux_normalized_projection_error(BL), RIM.weak_projection_error(Bμ),
                  RIM.aux_normalized_projection_error(Bμ))
            @test closed <= e <= closed * (1 + 1e-12)
        end
        # ‖T_m‖_{L²(μ)} = 1/√2 ≤ ‖T_m‖_∞ = 1 ≤ ‖T_m‖_{E_ρ} = ρ^m
        @test RIM.weak_by_strong_and_aux_bound(Bμ) == (1.0, 0.0)
        # ‖T_m‖_{E_ρ}/‖T_m‖_{L²(μ)} = √2 ρ^m for m ≤ d; closed form ρ^d √(2(d+1))
        swb = RIM.strong_weak_bound(Bμ)
        @test all(sqrt(2) * ρ^m <= swb for m = 0:d)
        @test ρ^d * sqrt(2(d + 1)) <= swb <= ρ^d * sqrt(2(d + 1)) * (1 + 1e-12)
    end
    # W^{3,1} strong, L²(μ) weak: ‖T_d(2x-1)‖_{W^{3,1}} ≤ Σ_{j≤3} 2^j T_d^{(j)}(1), with
    # T_d^{(j)}(1) = Π_{i<j}(d² - i²)/(2i + 1) the maximum of |T_d^{(j)}| on [-1, 1].
    Bμ = Chebyshev(16, 3, L2μ)
    swb = RIM.strong_weak_bound(Bμ)
    for d = 1:16
        Wd = sum(2^j * prod(big(d^2 - i^2) // (2i + 1) for i = 0:j-1; init = big(1) // 1)
                 for j = 0:3)
        @test sqrt(big(2)) * Wd <= swb
    end
end

@testset "bound_weak_norm_abstract(::Chebyshev, D)" begin
    B = Chebyshev(8, 3)
    c = (0.5, 1.0)     # a bare tuple: no norm to check, and not used by this bound
    # x ↦ 3x mod 1: three branches with |T'| = 3, Σ 1/3 = 1
    r = RIM.bound_weak_norm_abstract(B, mod1_dynamic(x -> 3x); dfly_coefficients = c)
    @test 1 <= r <= 1 + 1e-14
    # x ↦ 2x + x(1-x)/2 mod 1: T' = 5/2 - x decreases, so the minima are at the right ends,
    # x₁ = (5 - √17)/2 (where T = 1) and 1: (2/√17 + 2/3)^{1/2} ≈ 1.07319 (the docstring's 1.0732)
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    r = RIM.bound_weak_norm_abstract(B, D; dfly_coefficients = c)
    exact = sqrt(2 / sqrt(big(17)) + big(2) / 3)
    @test exact <= r <= exact + 1e-3
    @test round(r; digits = 4) == 1.0732
    @test_throws ArgumentError RIM.bound_weak_norm_abstract(B; dfly_coefficients = c)
    # x ↦ x² has T'(0) = 0
    @test_throws DomainError RIM.bound_weak_norm_abstract(B, PwMap([x -> x^2], [0, 1]);
                                                          dfly_coefficients = c)
end

@testset "_default_chol_bits tracks setprecision; BigFloat Gram factor" begin
    @test RIM._default_chol_bits(Float64) == 256
    n = 6
    P = _cheb01_monomials(n - 1)
    Gex = [_int01_product(P[i], P[j]) for i = 1:n, j = 1:n]
    setprecision(BigFloat, 400) do
        @test RIM._default_chol_bits(BigFloat) == 400
        U, Uinv = RIM._cheb_gram_factor(n, BigFloat)
        UtU = transpose(U) * U
        @test all(in_interval(BigFloat(Gex[i, j]), UtU[i, j]) for i = 1:n, j = 1:n)
        # 256 bits would cap the radii near 1e-75 (docstring of _cheb_gram_factor)
        @test maximum(radius.(U)) < 1e-100
        @test all(in_interval(i == j ? 1 : 0, (U*Uinv)[i, j]) for i = 1:n, j = 1:n)
    end
end

@testset "L²(dx) normbound and opnormbound with the Lebesgue Gram matrix" begin
    B = Chebyshev(8, 3)
    n = length(B)
    P = _cheb01_monomials(n - 1)
    Gex = [_int01_product(P[i], P[j]) for i = 1:n, j = 1:n]      # exact, rational
    rng = Random.MersenneTwister(11)

    # vectors: ‖f‖²_{L²(0,1)} = cᵀ G c, exact for the Float64 coefficients
    for c in ([1 / k for k = 1:n], randn(rng, n), ones(n))
        cr = Rational{BigInt}.(c)
        exact = sqrt(BigFloat(transpose(cr) * Gex * cr))
        nb = RIM.normbound(B, L2, c)
        @test exact <= nb <= exact * (1 + 1e-12)
        @test RIM.opnormbound(B, L2, c) == nb
    end
    # the integral covector w: w·c = ⟨f, 1⟩, so its dual norm is ‖1‖_{L²} = 1
    w = integral_covector(B)
    for wv in (w, mid.(collect(w))')
        r = RIM.opnormbound(B, L2, wv)
        @test 1 <= r <= 1 + 1e-12
    end

    # matrices: ‖M‖_{L²} = ‖R M R⁻¹‖₂ with Gex = RᵀR, R from a BigFloat Cholesky of the exact
    # Gram matrix; the Float64 opnorm of the conjugate is an estimate, compared with tolerances
    R = cholesky(Symmetric(BigFloat.(Gex))).U
    @test 1 <= RIM.opnormbound(B, L2, Matrix(1.0I, n, n)) <= 1 + 1e-10
    for _ = 1:2
        M = randn(rng, n, n)
        est = opnorm(Float64.(R * BigFloat.(M) / R))
        bnd = RIM.opnormbound(B, L2, M)
        @test est * (1 - 1e-12) <= bnd <= est * (1 + 1e-8)
        for _ = 1:5
            c = randn(rng, n)
            ratio = norm(R * BigFloat.(M * c)) / norm(R * BigFloat.(c))
            @test ratio <= bnd
        end
    end
end

@testset "bernstein_l2_resolvent_bound and bernstein_l1_l2_equivalence" begin
    using BallArithmetic: BallMatrix
    ρ = 1.5
    B = Chebyshev(8, Eρ(ρ))
    n = length(B)
    # for block = λI the resolvent at z is 1/(z - λ) in every norm
    for (λ, z) in ((0.5, 1.0), (0.5, 2.0), (-0.25, 1.0))
        blk = BallMatrix(λ * Matrix(1.0I, n - 1, n - 1))
        r = RIM.bernstein_l2_resolvent_bound(B, blk, z)
        @test 1 / abs(z - λ) <= r <= (1 / abs(z - λ)) * (1 + 1e-10)
    end
    # a general block: the norm of y is ‖D U⁻¹[0; y]‖₂, D = diag(ρ^k), Gram = UᵀU; here U is a
    # BigFloat Cholesky of the exact rational Gram matrix and the Float64 opnorm of
    # R X R⁻¹ (R from a QR of W = (D U⁻¹)[:, 2:end]) is an estimate of the true value
    P = _cheb01_monomials(n - 1)
    Gex = [_int01_product(P[i], P[j]) for i = 1:n, j = 1:n]
    U = cholesky(Symmetric(BigFloat.(Gex))).U
    W = (Diagonal([big(ρ)^(k - 1) for k = 1:n]) * inv(U))[:, 2:end]
    Rw = qr(W).R
    rng = Random.MersenneTwister(5)
    A = 0.3 * randn(rng, n - 1, n - 1) / sqrt(n)
    X = inv(I - BigFloat.(A))
    est = opnorm(Float64.(Rw * X / Rw))
    r = RIM.bernstein_l2_resolvent_bound(B, BallMatrix(A), 1.0)
    @test est * (1 - 1e-10) <= r <= est * (1 + 1e-6)

    # Cauchy–Schwarz: Σ|b_k|ρ^k ≤ √n (Σ b_k² ρ^{2k})^{1/2}, with equality at b_k = ρ^{-k}
    c = RIM.bernstein_l1_l2_equivalence(B)
    @test sqrt(n) <= c <= sqrt(n) * (1 + 1e-15)
    b = [big(ρ)^(-k) for k = 0:n-1]
    wl1(b) = sum(abs(b[k+1]) * big(ρ)^k for k = 0:n-1)
    wl2(b) = sqrt(sum(b[k+1]^2 * big(ρ)^(2k) for k = 0:n-1))
    @test wl1(b) <= c * wl2(b)
    @test wl1(b) >= c * wl2(b) * (1 - 1e-14)
end
