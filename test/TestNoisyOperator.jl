using RigorousInvariantMeasures, IntervalArithmetic, Test
import RigorousInvariantMeasures: norms_of_powers_recursive_noise

# Properties of the discretized noise operators of Galatolo, Monge, Nisoli, "Existence of
# noise induced order, a computer aided proof", Nonlinearity 33 (2020) 4237, checked on the
# kernels the package keeps and on the pipeline through `NoisyOperator`.
@testset "NoisyOperator and the noise kernels" begin

    kernels(B) = (k = length(B); l = k ÷ 32; [
        UniformKernelUlamPeriodic(B, l),
        UniformKernelUlamReflecting(B, l),
        UlamProjectedUniformKernelPeriodic(B, (2l + 1) // k),
        UlamProjectedUniformKernelReflecting(B, (2l + 1) // k),
    ])

    @testset "every kernel preserves mass and is an L¹ contraction" begin
        # The kernels are Markov operators (nonnegative, unit column sums), so ∫Kv = ∫v and
        # ‖Kv‖₁ ≤ ‖v‖₁ for v of any sign.
        for k in (128, 512)
            B = Ulam(k)
            v = [Base.sinpi(4(i - 0.5) / k) + 0.3Base.cospi(14(i - 0.5) / k) for i = 1:k]
            for K in kernels(B)
                w = K * copy(v)
                @test sum(w) ≈ sum(v) atol = 1e-12 * sum(abs, v)
                @test sum(abs, w) <= sum(abs, v) * (1 + 1e-12)
                # the interval product encloses the float one and keeps the same properties
                wi = K * interval.(v)
                @test all(in_interval(w[i], wi[i]) for i = 1:k)
                @test in_interval(sum(v), sum(wi))
            end
        end
    end

    @testset "Lebesgue measure is invariant for the doubling map with noise" begin
        # T(x) = 2x mod 1 preserves Lebesgue measure, and so does every kernel above, so
        # the constant density is a fixed point of K ∘ Q.
        D = mod1_dynamic(x -> 2x)
        B = Ulam(256)
        Q = DiscretizedOperator(B, D)
        for K in kernels(B)
            QK = NoisyOperator(Q, K)
            one = ones(length(B))
            @test all(in_interval(1.0, x) for x in QK * one)
            @test RigorousInvariantMeasures.residualbound(B, L1, QK, one) < 1e-10
            w = invariant_vector(B, QK; iter = 20)
            @test maximum(abs.(w .- 1)) < 1e-10
            norms = powernormbounds(B, QK)
            err = distance_from_invariant(B, QK, one, norms)
            @test 0 <= err < Inf
        end
    end

    @testset "the flat window and the projected kernel agree within δ/(2ξ)" begin
        # For ξ = (2l+1)δ the distance between UniformKernelUlam and π N_ξ π in L¹ is
        # δ/(2ξ) = 1/(2(2l+1)) (UlamProjectedUniformKernel docstring); checked on unit
        # vectors, where the L¹ norm of the difference is attained, and on a signed vector.
        for (k, l) in ((128, 4), (512, 16))
            B = Ulam(k)
            bound = 1 / (2(2l + 1))
            for bc in (:periodic, :reflecting)
                Kf = UniformKernelUlam(Val(bc), B, l)
                Kp = UlamProjectedUniformKernel(Val(bc), B, (2l + 1) // k)
                for v in ([i == k ÷ 2 ? 1.0 : 0.0 for i = 1:k],
                          [Base.sinpi(6(i - 0.5) / k) for i = 1:k])
                    d = Kf * interval.(v) - Kp * interval.(v)
                    @test sup(sum(abs.(d))) <= bound * sum(abs, v) * (1 + 1e-10)
                end
            end
        end
    end

    @testset "two-grid bounds dominate the norms of the fine operator" begin
        # Lemma 29 of Galatolo-Monge-Nisoli: bounds C_k ≥ ‖L_c^k|_V‖ on a partition give
        # bounds on a refinement. They must dominate ‖L_f^k v‖₁/‖v‖₁ for every v in V,
        # computed here in interval arithmetic on v = e₁ - e_{j+1}, a lower bound of the norm.
        D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
        Bc, Bf = Ulam(128), Ulam(256)
        ξ = 9 // 128
        for bc in (:periodic, :reflecting)
            Kc = UlamProjectedUniformKernel(Val(bc), Bc, ξ)
            Kf = UlamProjectedUniformKernel(Val(bc), Bf, ξ)
            QKc = NoisyOperator(DiscretizedOperator(Bc, D), Kc)
            QKf = NoisyOperator(DiscretizedOperator(Bf, D), Kf)
            m = 8
            coarse = powernormbounds(Bc, QKc)[1:m]
            twogrid = finepowernormbounds(Bc, Bf, QKf, coarse)
            recursive = norms_of_powers_recursive_noise(Bc, Kc, coarse)
            @test all(recursive[1:m] .<= twogrid[1:m] .* (1 + 1e-12))
            k = length(Bf)
            for j in (1, k ÷ 3, k - 1)
                v = zeros(Interval{Float64}, k)
                v[1], v[j+1] = interval(1), interval(-1)
                nv = 2.0
                for n = 1:m
                    v = QKf * v
                    lower = inf(sum(abs.(v))) / nv
                    @test lower <= recursive[n]
                    @test lower <= twogrid[n]
                end
            end
        end
    end

    @testset "the deprecated names forward to the NoisyOperator methods" begin
        D = mod1_dynamic(x -> 2x)
        B = Ulam(64)
        Q = DiscretizedOperator(B, D)
        K = UniformKernelUlamPeriodic(B, 2)
        QK = NoisyOperator(Q, K)
        old = @test_deprecated powernormboundsnoise(B; Q = Q, NK = K)
        @test old == powernormbounds(B, QK)
        w = @test_deprecated invariant_vector_noise(B, Q, K; iter = 5)
        @test w == invariant_vector(B, QK; iter = 5)
        @test (@test_deprecated distance_from_invariant_noise(B, Q, K, w, old)) ==
              distance_from_invariant(B, QK, w, old)
        @test (@test_deprecated RigorousInvariantMeasures.residualboundnoise(B, L1, Q, K, w)) ==
              RigorousInvariantMeasures.residualbound(B, L1, QK, w)
        Bf = Ulam(128)
        Qf = DiscretizedOperator(Bf, D)
        Kf = UniformKernelUlamPeriodic(Bf, 4)
        @test (@test_deprecated finepowernormboundsnoise(B, Bf, old; Qfine = Qf, NKfine = Kf)) ==
              finepowernormbounds(B, Bf, NoisyOperator(Qf, Kf), old)
    end

    @testset "abstract two-grid bounds; a given ‖Q‖ in norms_of_powers_noise" begin
        D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
        Bc, Bf = Ulam(128), Ulam(256)
        Kc = UlamProjectedUniformKernel(Val(:periodic), Bc, 9 // 128)
        Kf = UlamProjectedUniformKernel(Val(:periodic), Bf, 9 // 128)
        Qc = DiscretizedOperator(Bc, D)
        m = 8
        coarse = powernormbounds(Bc, NoisyOperator(Qc, Kc))[1:m]
        abstract = abstractpowernormboundsnoise(Bc, Kc, coarse)
        recursive = norms_of_powers_recursive_noise(Bc, Kc, coarse)
        @test length(abstract) == m + 1
        @test all(abstract .<= 1)
        # the recursive form keeps the norms of the fine powers and is at least as tight
        @test all(recursive[1:m+1] .<= abstract .* (1 + 1e-12))
        # both bound ‖L_f^k v‖₁/‖v‖₁ from below on v = e₁ - e_{k/3+1}, in interval arithmetic
        QKf = NoisyOperator(DiscretizedOperator(Bf, D), Kf)
        k = length(Bf)
        v = zeros(Interval{Float64}, k)
        v[1], v[k÷3+1] = interval(1), interval(-1)
        for n = 1:m
            v = QKf * v
            @test inf(sum(abs.(v))) / 2 <= abstract[n]
        end

        # passing ‖Q‖ as computed reproduces the computed bounds; a larger value gives
        # larger ones
        f = integral_covector(Bc)
        base = norms_of_powers_noise(Bc, L1, m, Qc, Kc, f)
        nQ = RigorousInvariantMeasures.NoiseStepBound(Bc, L1, Qc, Kc).map_norm
        @test norms_of_powers_noise(Bc, L1, m, Qc, Kc, f; normQ = nQ) == base
        @test all(norms_of_powers_noise(Bc, L1, m, Qc, Kc, f; normQ = 2nQ) .>= base)
    end
end
