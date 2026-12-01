using RigorousInvariantMeasures
using Test

const RIM = RigorousInvariantMeasures

@testset "SpectralCertification" begin

    @testset "bN_constant" begin
        # b_1 = b · a^0 M^0 = b
        @test RIM.bN_constant(0.5, 1.0, 1.0, 1) == 1.0
        @test RIM.bN_constant(0.5, 2.0, 1.0, 1) == 2.0

        # b_2 = b * (a^1 M^0 + a^0 M^1) = b * (a + M)
        @test RIM.bN_constant(0.5, 2.0, 1.0, 2) ≥ 2.0 * (0.5 + 1.0) - 1e-12

        # When M = 1, b_N = b * (a^(N-1) + a^(N-2) + ... + 1) = b * (1 - a^N) / (1 - a)
        a, b = 0.5, 3.0
        N = 5
        expected = b * (1 - a^N) / (1 - a)
        got = RIM.bN_constant(a, b, 1.0, N)
        @test got ≥ expected - 1e-10
        @test got ≤ expected + 1e-10

        # Argument validation
        @test_throws ArgumentError RIM.bN_constant(0.5, 1.0, 1.0, 0)
    end

    @testset "_SN_bound" begin
        # Geometric form: |z|>M=1, ∑_{ℓ=0}^{N-1} (1/|z|)^ℓ / |z|
        # = (1 - |z|^{-N}) / (|z| - 1)
        abs_z = 2.0
        N = 4
        expected = (1 - abs_z^(-N)) / (abs_z - 1)
        got = RIM._SN_bound(abs_z, N; M = 1.0)
        @test got ≥ expected - 1e-10
        @test got ≤ expected + 1e-10

        # With explicit norm_powers all equal to 1: same answer
        got2 = RIM._SN_bound(abs_z, N; norm_powers = ones(N))
        @test got2 ≥ expected - 1e-10
        @test got2 ≤ expected + 1e-10

        # Sharper sequence gives a tighter bound
        powers_decay = [1.0, 0.5, 0.25, 0.125]
        got_sharp = RIM._SN_bound(abs_z, N; norm_powers = powers_decay)
        @test got_sharp < expected

        # Sharp value: 1/|z| * ∑ p_ℓ / |z|^ℓ
        sharp_expected = sum(powers_decay[ℓ+1] / abs_z^ℓ for ℓ = 0:N-1) / abs_z
        @test got_sharp ≥ sharp_expected - 1e-10
        @test got_sharp ≤ sharp_expected + 1e-10

        # Argument validation
        @test_throws ArgumentError RIM._SN_bound(abs_z, 0; M = 1.0)
        @test_throws ArgumentError RIM._SN_bound(abs_z, N) # neither supplied
        @test_throws ArgumentError RIM._SN_bound(abs_z, N; M = 1.0, norm_powers = ones(N))
        @test_throws ArgumentError RIM._SN_bound(abs_z, N; norm_powers = ones(N - 1))
    end

    @testset "strong_resolvent_lift (Prop A.7)" begin
        # 2x-mod1: full-branch expanding, lam=1/2, dist=0, so DFLY (a,b) = (0.5, 0.0)
        # With b=0, the formula collapses: ℛ_s(z, L) ≤ 1 / (|z| - a).
        B = Ulam(64)
        D = mod1_dynamic(x -> 2 * x)
        abs_z = 1.5
        R_w_coarse = 10.0
        got = strong_resolvent_lift(B, D, abs_z, R_w_coarse)
        expected = 1.0 / (abs_z - 0.5)
        @test got ≥ expected - 1e-10
        @test got ≤ expected + 1e-10
    end

    @testset "strong_resolvent_lift with the iterates (generalized Prop A.7)" begin
        using RigorousInvariantMeasures: ⊕₊, ⊗₊, ⊖₋, ⊘₊
        B = Ulam(64)
        D = mod1_dynamic(x -> 2 * x + 0.1 * RIM.sinpi(2x))
        z, R, δ, E = 0.95, 7.0, 1e-3, 1.0
        # one pair: the formula of Prop A.7, bit for bit
        a, b = 0.6, 2.0
        old = ((b ⊗₊ R ⊗₊ E) ⊕₊ 1.0) ⊘₊ ((z ⊖₋ a) ⊖₋ (b ⊗₊ R ⊗₊ δ))
        @test strong_resolvent_lift(B, D, z, R; dfly_coefficients = (a, b), δ, E_sw = E) == old
        # two pairs, by hand: n = 1 fails (a₁ > |z|), n = 2 closes
        p1, p2 = (1.2, 2.0), (0.5, 3.0)
        S2 = z + (p1[1] + p1[2] * E)
        hand = (p2[2] * R * E + S2) / (z^2 - p2[1] - p2[2] * R * δ)
        got = strong_resolvent_lift(B, D, z, R; dfly_coefficients = [p1, p2], δ, E_sw = E)
        @test hand <= got <= hand * (1 + 1e-12)
        @test strong_resolvent_lift(B, D, z, R; dfly_coefficients = [p1], δ, E_sw = E) == Inf
        # a triple is the pairs (C Aʲ, B), and is not a one-step pair
        t = dfly_triple(VarInterval, L1, 3.0, 0.5, 2.0)
        @test_throws ArgumentError ((x, y) = t)
        @test_throws ArgumentError t[1]
        pairs = [(3.0 * 0.5^j, 2.0) for j = 1:8]
        @test strong_resolvent_lift(B, D, z, R; dfly_coefficients = t, δ, iterates = 8) ≈
              strong_resolvent_lift(B, D, z, R; dfly_coefficients = pairs, δ) rtol = 1e-12
        @test collect(dfly_triple(VarInterval, L1, 1.0, 0.5, 2.0)) == [0.5, 2.0]
        @test_throws ArgumentError dfly_triple(VarInterval, L1, 0.5, 0.5, 2.0)
    end

    @testset "one-step consumers and the triple" begin
        D = mod1_dynamic(x -> 2 * x + 0.1 * RIM.sinpi(2x))
        B = Ulam(64)
        pair = dfly(VarInterval, L1, D)
        # the fixed-point bound: B/(1 - A) for a pair, B for a triple
        @test RIM._fixed_point_strong_bound(pair) == pair.B ⊘₊ (1.0 ⊖₋ pair.A)
        t = dfly_triple(VarInterval, L1, 2.0, 0.5, 3.0)
        @test RIM.invariant_measure_strong_norm_bound(B, D; dfly_coefficients = t) == 3.0
        @test_throws ArgumentError RIM._fixed_point_strong_bound(dfly_triple(VarInterval, L1, 2.0, 1.5, 3.0))
        # a consumer of the one-step pair refuses a triple
        @test_throws ArgumentError RIM.norms_of_powers_dfly(B, D, 3; dfly_coefficients = t)
        # Prop A.14 with a triple: a^N -> C A^N, b_N -> B M₂
        z, K, N, Mk = 0.9, 5.0, 4, 1.0
        Δ, Esw, Ews, M2 = 1e-4, 1.0, 128.0, 1.0
        aN, bN = 2.0 * 0.5^N, 3.0 * M2
        SN = sum(Mk^l / z^(l + 1) for l = 0:N-1)
        factor = aN * Ews + bN
        β̃ = Δ * K * factor / z^N
        hand = (SN + Esw * K * factor / z^N) / (1 - β̃)
        got = coarse_fine_weak_resolvent(B, D, z, K; N, dfly_coefficients = t, Δ_k = Δ,
                                         E_sw = Esw, E_k_ws = Ews, M_2 = M2, M_k_weak = Mk)
        @test hand <= got <= hand * (1 + 1e-12)
    end

    @testset "Prop A.14 and projector_distance_bound with the pairs of the iterates" begin
        # Regression, 2026-11-30: projector_distance_bound passes the same dfly_coefficients
        # to strong_resolvent_lift and to coarse_fine_weak_resolvent, and a vector of pairs
        # threw in the second. The constants below exercise the code path; they are not the
        # DFLY constants of the map.
        D = mod1_dynamic(x -> 2 * x + 0.1 * RIM.sinpi(2x))
        B = Ulam(64)
        pairs = [(1.5, 2.0), (0.9, 3.0), (0.5, 4.0)]
        z, K, Mk = 0.9, 5.0, 1.0
        Δ, Esw, Ews, M2 = 1e-4, 1.0, 128.0, 1.0
        for N in (2, 3)
            aN, bN = pairs[N][1], pairs[N][2] * M2
            SN = sum(Mk^l / z^(l + 1) for l = 0:N-1)
            factor = aN * Ews + bN
            hand = (SN + Esw * K * factor / z^N) / (1 - Δ * K * factor / z^N)
            got = coarse_fine_weak_resolvent(B, D, z, K; N, dfly_coefficients = pairs, Δ_k = Δ,
                                             E_sw = Esw, E_k_ws = Ews, M_2 = M2, M_k_weak = Mk)
            @test hand <= got <= hand * (1 + 1e-12)
        end
        @test_throws ArgumentError coarse_fine_weak_resolvent(B, D, z, K; N = 4,
            dfly_coefficients = pairs, M_k_weak = Mk)
        @test_throws ArgumentError coarse_fine_weak_resolvent(B, D, z, K; N = 2,
            dfly_coefficients = pairs)          # the default M_k_weak needs a one-step pair
        if Base.get_extension(RigorousInvariantMeasures, :FFTWExt) !== nothing
            Dc = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
            Bc, Bf = Chebyshev(16, 3), Chebyshev(32, 3)
            r = projector_distance_bound(Bc, Bf, Dc, DiscretizedOperator(Bc, Dc),
                DiscretizedOperator(Bf, Dc), 0.1; N = 2, samples = 64,
                dfly_coefficients = [(0.8366, 15.3), (0.7, 16.0)])
            @test r.projector_distance >= 0
        end
    end

    @testset "dfly_iterates (Lipschitz pairs of Lʲ from the iterates of T)" begin
        D = mod1_dynamic(x -> 2 * x + 0.1 * RIM.sinpi(2x))
        B = Hat(64; weak = L2)
        it = dfly_iterates(B, D, 4)
        @test length(it) == 4
        @test it[1].A == dfly(Lipschitz, L1, D).A
        @test it[2].A == dfly(Lipschitz, L1, D ∘ D).A
        @test it[1].A > 1 && it[4].A < 1     # 2.49 and 0.50 on 2026-11-30
    end

    @testset "two_norm_resolvent_lift (prop:bridge) and two_norm_fixed_point_bound" begin
        A, B, Rb, δ = 0.5, 10.0, 3.0, 1e-4
        E = 1.03
        r = two_norm_resolvent_lift(A, B, Rb, δ; E_sw = E)
        D = (1 - A) * (1 - Rb * δ) - B * Rb * δ
        R = ((1 - A + B) * Rb * ((1 - A) * E + δ) / D + 1) / (1 - A)
        @test RIM.IntervalArithmetic.inf(r.D) <= D <= RIM.IntervalArithmetic.sup(r.D)
        @test RIM.IntervalArithmetic.inf(r.R) <= R * (1 + 1e-14) && R <= RIM.IntervalArithmetic.sup(r.R) * (1 + 1e-14)
        # no D_N > 0, no bound
        @test two_norm_resolvent_lift(A, B, Rb, 1e-1; E_sw = E).R === nothing
        @test_throws ArgumentError two_norm_resolvent_lift(1.0, B, Rb, δ; E_sw = E)
        # E_sw is required, and R_s grows with it
        @test_throws UndefKeywordError two_norm_resolvent_lift(A, B, Rb, δ)
        @test RIM.IntervalArithmetic.sup(two_norm_resolvent_lift(A, B, Rb, δ; E_sw = 1.0).R) < RIM.IntervalArithmetic.inf(r.R)
        h = two_norm_fixed_point_bound(A, B; T = BigFloat)
        @test h isa RIM.IntervalArithmetic.Interval{BigFloat}
        @test RIM.IntervalArithmetic.inf(h) <= 21 <= RIM.IntervalArithmetic.sup(h)
    end

    @testset "Prop A.14 scalar formula" begin
        # Synthetic check: Δ_k = 0 ⇒ β̃ = 0 ⇒ formula collapses to
        # S_N + |z|^{-N} E_sw K(z) (a^N E_{k,w→s} + b_N)
        a, b, M = 0.4, 1.0, 1.0
        Δ_k = 0.0
        K_z = 5.0
        E_sw = 1.0
        E_k_ws = 8.0
        N = 3
        abs_z = 2.0
        M_k = 1.0

        bN = RIM.bN_constant(a, b, M, N)
        SN = RIM._SN_bound(abs_z, N; M = M_k)
        factor = a^N * E_k_ws + bN
        expected = SN + abs_z^(-N) * E_sw * K_z * factor

        got = RIM._coarse_fine_weak_resolvent_scalar(
            abs_z, K_z, M_k;
            a = a, b = b, M_aux = M, Δ_k = Δ_k,
            E_sw = E_sw, E_k_ws = E_k_ws, N = N,
        )
        @test got ≥ expected - 1e-10
        @test got ≤ expected + 1e-10

        # With Δ_k > 0 (perturbation closes): bound is larger but still finite
        Δ_k_pos = 1e-3
        got_pert = RIM._coarse_fine_weak_resolvent_scalar(
            abs_z, K_z, M_k;
            a = a, b = b, M_aux = M, Δ_k = Δ_k_pos,
            E_sw = E_sw, E_k_ws = E_k_ws, N = N,
        )
        @test got_pert > got
        @test isfinite(got_pert)

        # If Δ_k is large enough that β̃ ≥ 1, formula returns Inf
        Δ_k_huge = 1e10
        got_huge = RIM._coarse_fine_weak_resolvent_scalar(
            abs_z, K_z, M_k;
            a = a, b = b, M_aux = M, Δ_k = Δ_k_huge,
            E_sw = E_sw, E_k_ws = E_k_ws, N = N,
        )
        @test isinf(got_huge)
    end

    @testset "abstract_weak_norm_bound" begin
        # Ulam has (S₁, S₂) = (0, 1), M₂ = 1, so the bound collapses to 1.
        B = Ulam(64)
        D = mod1_dynamic(x -> 2 * x)
        dfly_co = RIM.dfly(RIM.strong_norm(B), RIM.aux_norm(B), D)
        got = RIM.abstract_weak_norm_bound(B; dfly_coefficients = dfly_co)
        @test got ≥ 1.0 - 1e-12
        @test got ≤ 1.0 + 1e-12
    end

    @testset "Basis-aware coarse_fine_weak_resolvent (Ulam)" begin
        # 2x-mod1 on Ulam(64). With b = 0 for the doubling map, b_N = 0 and
        # the bound is well-behaved. Verify it stays finite and grows when
        # Δ_k grows.
        B = Ulam(64)
        D = mod1_dynamic(x -> 2 * x)
        abs_z = 1.5
        K_z = 2.0
        N = 6

        got = coarse_fine_weak_resolvent(B, D, abs_z, K_z; N = N)
        @test isfinite(got)
        @test got > 0

        # Sharper M_k vector (all-ones is the trivial L¹-preserving bound)
        got_vec = coarse_fine_weak_resolvent(
            B, D, abs_z, K_z; N = N, M_k_weak = ones(N),
        )
        @test isfinite(got_vec)

        # Refining Δ_k tightens the bound monotonically.
        got_tight = coarse_fine_weak_resolvent(
            B, D, abs_z, K_z; N = N, Δ_k = 1e-6,
        )
        got_loose = coarse_fine_weak_resolvent(
            B, D, abs_z, K_z; N = N, Δ_k = 1e-2,
        )
        @test got_tight ≤ got_loose
    end

    @testset "projector_distance_bound (smoke)" begin
        # Smoke test on a tiny coarse-fine Fourier setup. CertifScripts is
        # run only on the *coarse* matrix; Prop A.7 + A.14 propagate to the
        # fine level. `BallMatrix(Q.L)` requires a dense matrix, so Ulam
        # (sparse) is not usable here.
        if Base.get_extension(RigorousInvariantMeasures, :FFTWExt) !== nothing
            # The Fourier W{s,1} projection error is derived for s >= 2 only, so on
            # W{1,1} the bound now throws; until 2026-11-25 it ran on (2πK)^{-1}, which
            # is not a bound. W{2,1} needs the Symbolics extension for its DFLY, which this
            # file does not load, so the smoke test of projector_distance_bound on a
            # Fourier basis is reduced to this check.
            B_coarse = FourierAdjoint(FourierPoints(128, Float64), 8,
                                       W{1,1}(), L2())
            B_fine = FourierAdjoint(FourierPoints(128, Float64), 16,
                                     W{1,1}(), L2())
            D = mod1_dynamic(x -> 2 * x)
            Q_coarse = DiscretizedOperator(B_coarse, D)
            Q_fine = DiscretizedOperator(B_fine, D)
            @test_throws ArgumentError projector_distance_bound(
                B_coarse, B_fine, D, Q_coarse, Q_fine, 0.1;
                samples = 32, N = 4,
            )
        end
    end

    @testset "coarse_fine_weak_resolvent_auto_N" begin
        # Ulam M = 1 so Cor A.16 needs 0 < a < M — choose a < 1 dynamic.
        B = Ulam(64)
        D = mod1_dynamic(x -> 2 * x)
        abs_z = 1.5
        K_z = 2.0

        (R, N_k) = coarse_fine_weak_resolvent_auto_N(B, D, abs_z, K_z)
        @test isfinite(R)
        @test N_k ≥ 1

        # Override μ inside (a, M)
        (R2, N_k2) = coarse_fine_weak_resolvent_auto_N(B, D, abs_z, K_z; μ = 0.7)
        @test isfinite(R2)
        @test N_k2 ≥ 1
    end

end
