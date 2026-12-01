using RigorousInvariantMeasures, IntervalArithmetic, Test
using LinearAlgebra, SparseArrays, Random
using BallArithmetic: BallMatrix
const RIMg = RigorousInvariantMeasures

# Enclosure of the product of two interval matrices, entry by entry.
_imul(A, B) = [sum(A[i, k] * B[k, j] for k in axes(A, 2)) for i in axes(A, 1), j in axes(B, 2)]

@testset "operator_ballmatrix is L + e w" begin
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    B = Chebyshev(16, 3)
    Q = DiscretizedOperator(B, D)
    # the rank-one correction is not negligible: Q.L is not the operator
    @test maximum(abs.(Q.e .* mid.(collect(Q.w)))) > 1e-8   # outer product e w
    A = operator_ballmatrix(Q)
    n = length(B)
    for i = 1:n, j = 1:n
        x = Q.L[i, j] + Q.e[i] * Q.w[j]
        @test abs(A.c[i, j] - mid(x)) <= A.r[i, j]
    end
    # f A ∋ f entrywise, f the integral covector
    f = interval.(vec(collect(integral_covector(B))))
    fA = BallMatrix(permutedims(f)) * A
    @test all(j -> abs(fA.c[1, j] - mid(f[j])) <= fA.r[1, j] + radius(f[j]), 1:n)
end

@testset "L² Gram factors" begin
    # Chebyshev, Lebesgue: R'R ∋ G, R R⁻¹ ∋ I
    B = Chebyshev(16, 3)
    F = l2_gram_factor(B)
    R, Rinv = RIMg.gram_dense(F)
    G = gram_matrix(B; measure = :lebesgue)
    RtR = _imul(permutedims(R), R)
    @test all(!isempty_interval(intersect_interval(RtR[i, j], G[i, j])) for i = 1:17, j = 1:17)
    RRi = _imul(R, Rinv)
    @test all(in_interval(i == j ? 1 : 0, RRi[i, j]) for i = 1:17, j = 1:17)

    # Hat: G = (h/6) circ(1, 4, 1)
    for n in (5, 16)
        F = l2_gram_factor(Hat(n))
        R, Rinv = RIMg.gram_dense(F)
        RtR = _imul(permutedims(R), R)
        h = interval(1) / interval(n)
        for i = 1:n, j = 1:n
            d = mod(j - i, n)
            g = d == 0 ? 4 * h / 6 : (d == 1 || d == n - 1) ? h / 6 : interval(0)
            @test !isempty_interval(intersect_interval(RtR[i, j], g))
        end
        RRi = _imul(R, Rinv)
        @test all(in_interval(i == j ? 1 : 0, RRi[i, j]) for i = 1:n, j = 1:n)
    end
    @test_throws ArgumentError l2_gram_factor(Hat([0.0, 0.3, 0.5, 1.0]))
    @test l2_gram_factor(FourierAnalytic(4, 32)) === nothing
    @test_throws ArgumentError l2_gram_factor(Ulam(8))
end

@testset "rounding constants of the matvec stages" begin
    # Each stage: ‖apply(x) − X̃x‖ ≤ η‖x‖ + ζ against X̃x in BigFloat, X̃ the Float64 data; the
    # radius part of η is not exercised here, only that the rounding part is not undercut.
    rng = Random.MersenneTwister(7)
    D = mod1_dynamic(x -> 2 * x + 0.1 * RIMg.sinpi(2x))
    B = Hat(64; weak = L2)
    Q = DiscretizedOperator(B, D)
    st = RIMg._operator_stage(Q)
    Lm, _, em, _, wm, _ = RIMg._operator_parts(Q)
    Rs, Ris = RIMg._gram_stages(l2_gram_factor(B))
    F = l2_gram_factor(B)
    α, β, c, σ = big(mid(F.α)), big(mid(F.β)), big(mid(F.c)), big(mid(F.σ))
    Sb(x, s) = circshift(x, s)
    for _ = 1:5
        x = randn(rng, 64)
        xb = big.(x)
        exact = big.(Matrix(Lm)) * xb .+ big.(em) .* sum(big.(wm) .* xb)
        @test norm(big.(st.apply(x)) - exact) <= st.η * norm(x) + st.ζ
        @test norm(big.(Rs.apply(x)) - (α .* xb .+ β .* Sb(xb, -1))) <= Rs.η * norm(x) + Rs.ζ
        # (I - cS)⁻¹ in BigFloat by the exact circulant formula
        y = sum(c^k .* Sb(xb, -k) for k = 0:63) ./ (1 - c^64)
        @test norm(big.(Ris.apply(x)) - σ .* y) <= Ris.η * norm(x) + Ris.ζ
    end
end

@testset "certify_spectral_gap_discretized, dense route on Chebyshev" begin
    for D in (mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x)),
              PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1]))
        B = Chebyshev(16, 3)
        Q = DiscretizedOperator(B, D)
        c = certify_spectral_gap_discretized(B, Q)
        @test c.route === :dense
        @test 0 < c.spectral_gap <= 1 - c.ρ
        @test isfinite(c.M_inf) && isfinite(c.projector_error) && c.α < 1
        # consistency with the Float64 eigenvalues of the operator L + e w (not of Q.L)
        λ = eigvals(mid.(Matrix(Q.L) .+ Q.e .* collect(Q.w)))
        λ = λ[sortperm(abs.(λ); rev = true)]
        @test abs(λ[1] - 1) < 1e-10
        @test abs(λ[2]) < c.ρ
    end
    B = Chebyshev(16, 3)
    Q = DiscretizedOperator(B, PwMap([x -> 2x, x -> 2 - 2x], [0, 0.5, 1]))
    @test_throws ArgumentError certify_spectral_gap_discretized(B, Q; route = :sparse)
    # the released name is a deprecated alias
    @test (@test_deprecated RIMg.certify_spectral_gap(B, Q)).ρ == certify_spectral_gap_discretized(B, Q).ρ
end

@testset "certify_spectral_gap_discretized, contour above the DFLY contraction" begin
    # (a, b) as basis_dfly gives them for Chebyshev(n, 3, D) on this map with the Symbolics
    # extension (a = 0.8365758754863817, b = 15.302428456999534); only a enters here
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    B = Chebyshev(16, 3)
    Q = DiscretizedOperator(B, D)
    ab = (0.8365758754863817, 15.302428456999534)
    c = certify_spectral_gap_discretized(B, Q; dfly_coefficients = ab)
    @test c.ρ ≈ sqrt(ab[1]) atol = 1e-12      # λ̃₂ ≈ 0.578 < a, so ℓ = a
    @test ab[1] < c.min_abs_z <= c.ρ
    @test_throws ArgumentError certify_spectral_gap_discretized(B, Q; radius = 0.8,
                                                                 dfly_coefficients = ab)
    k = certify_spectral_gap_discretized(B, Q; route = :krylov, ks = 8, Leig = 16,
                                         dfly_coefficients = ab)
    @test k.min_abs_z == k.ρ > ab[1]
    # without the coefficients the contour sits at √λ̃₂ ≈ 0.76, below a
    @test certify_spectral_gap_discretized(B, Q).ρ < ab[1]
end

@testset "certify_spectral_gap_discretized, krylov route" begin
    # Chebyshev: the dense Gram factor, back substitution in the matvec
    D = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
    B = Chebyshev(16, 3)
    Q = DiscretizedOperator(B, D)
    k = certify_spectral_gap_discretized(B, Q; route = :krylov, ks = 8, Leig = 16)
    d = certify_spectral_gap_discretized(B, Q; route = :dense)
    @test k.route === :krylov
    @test k.gap.certified && k.projector.ok
    @test 0 < k.spectral_gap <= 1 - k.ρ
    @test abs(k.ρ - d.ρ) < 1e-6        # the same contour radius, from two estimates of λ₂
    @test k.linop.epsA < 1e-10

    # Hat, C¹ strong and L² weak: the circulant Gram factor and the sparse L + e w
    D = mod1_dynamic(x -> 2 * x + 0.1 * RIMg.sinpi(2x))
    B = Hat(64; strong = C1, weak = L2)
    Q = DiscretizedOperator(B, D)
    k = certify_spectral_gap_discretized(B, Q; route = :krylov, ks = 32, order = 16, radius = :arithmetic)
    @test k.gap.certified && k.projector.ok
    @test 0 < k.spectral_gap <= 1 - k.ρ
    λ = eigvals(mid.(Matrix(Q.L) .+ Q.e .* collect(Q.w)))
    λ = λ[sortperm(abs.(λ); rev = true)]
    @test abs(λ[1] - 1) < 1e-10 && abs(λ[2]) < k.ρ
end

@testset "certify_spectral_gap_discretized, dense route on Fourier" begin
    B = FourierAnalytic(16, 64)
    Q = DiscretizedOperator(B, mod1_dynamic(x -> 2 * x + 0.1 * RIMg.sinpi(2x)))
    c = certify_spectral_gap_discretized(B, Q; route = :dense)
    @test c.gram === nothing
    @test 0 < c.spectral_gap <= 1 - c.ρ
end

@testset "L²(μ) Gram factor; the Fourier linop; the DFLY rate" begin
    # Chebyshev with weak norm L2μ: R'R ∋ the arcsine Gram matrix, R R⁻¹ ∋ I
    B = Chebyshev(16, 3, L2μ)
    R, Rinv = RIMg.gram_dense(l2_gram_factor(B))
    G = gram_matrix(B; measure = :arcsine)
    RtR = _imul(permutedims(R), R)
    @test all(!isempty_interval(intersect_interval(RtR[i, j], G[i, j])) for i = 1:17, j = 1:17)
    @test all(in_interval(i == j ? 1 : 0, _imul(R, Rinv)[i, j]) for i = 1:17, j = 1:17)

    # Fourier: no Gram factor, so the linop is the operator itself, with complex entries; the
    # rounding model holds against the product in BigFloat
    import FFTW
    D = mod1_dynamic(x -> 2 * x + 0.1 * RIMg.sinpi(2x))
    BF = FourierAnalytic(8, 64)
    Q = DiscretizedOperator(BF, D)
    op, info = conjugated_linop(BF, Q)
    @test info.gram === nothing
    Lm = big.(RIMg._mid.(Matrix(Q.L)))
    rng = Random.MersenneTwister(3)
    for _ = 1:5
        x = randn(rng, ComplexF64, length(BF))
        @test norm(big.(info.Amul(x)) - Lm * big.(x)) <= info.E * norm(x) + info.Z
    end
    @test info.a_lo <= opnorm(Float64.(abs.(Lm)))
    # an integral-preserving operator has no rank-one part
    QU = DiscretizedOperator(Ulam(16), D)
    _, _, em, er, wm, wr = RIMg._operator_parts(QU)
    @test QU isa IntegralPreservingDiscretizedOperator && isempty(em) && isempty(wm)
    # the radius of a complex entry bounds both parts of the distance to its midpoint
    z = complex(interval(1, 2), interval(0, 4))
    @test RIMg._mid(z) == complex(1.5, 2.0)
    @test RIMg._rad_up(z) >= 0.5 + 2.0

    # the rate of a one-step pair is its A, rounded up, as for the bare tuple
    @test RIMg._dfly_rate(DFLYCoefficients(VarInterval, L1, 0.3, 2.0)) == RIMg._dfly_rate((0.3, 2.0)) == 0.3
end
