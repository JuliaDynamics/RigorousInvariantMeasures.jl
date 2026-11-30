@testset "NoiseKernel regressions" begin

    using Test
    using IntervalArithmetic
    using RigorousInvariantMeasures
    import RigorousInvariantMeasures:
        UniformKernelUlamPeriodic, UniformKernelUlamReflecting, gamma,
        UlamProjectedUniformKernelReflecting

    # A density that is not symmetric and piles mass against the left edge, so
    # that a boundary condition applied wrongly shows up in the total mass.
    edge_heavy(k) = [exp(-20 * ((i - 0.5) / k - 0.05)^2) for i = 1:k]

    @testset "reflecting kernels are Markov on an edge-heavy density" begin
        # Reflecting the input rather than folding the output loses O(1/k) of the mass.
        for k in (64, 256, 1024)
            B = Ulam(k)
            v = edge_heavy(k)
            l = max(1, k ÷ 40)
            for K in (UniformKernelUlamReflecting(B, l),
                      UlamProjectedUniformKernelReflecting(B, (2l + 1) // k))
                w = K * copy(v)
                @test sum(w) ≈ sum(v) rtol = 1e-13
            end
        end
    end

    @testset "reflecting kernels accept intervals" begin
        k = 256
        B = Ulam(k)
        v = edge_heavy(k)
        for K in (UniformKernelUlamReflecting(B, 6),
                  UlamProjectedUniformKernelReflecting(B, 13 // k))
            w = K * copy(v)
            wi = K * interval.(v)
            @test all(in_interval(w[i], wi[i]) for i = 1:k)
        end
    end

    @testset "UniformNoiseUlam is removed and says what to use" begin
        err = try
            UniformNoiseUlam(0.05, Ulam(64))
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("UniformKernelUlam", err.msg) && occursin("UlamProjectedUniformKernel", err.msg)
    end

    @testset "kernel enclosure contains the exact product and is near rounding level" begin
        # The interval product must contain the exact window average, computed here in
        # 256-bit arithmetic independently of the kernel, and its radius must be of the
        # order of the rounding of a window sum, γₙ (K|v|)ᵢ, not of ‖v‖₁.
        setprecision(BigFloat, 256) do
            for k in (1024, 4096)
                B = Ulam(k)
                l = k ÷ 40
                n = 2l + 1
                K = UniformKernelUlamPeriodic(B, l)
                v = edge_heavy(k)
                vb = big.(v)
                exact = [sum(vb[mod1(j, k)] for j = (i-l):(i+l)) / n for i = 1:k]
                wi = K * interval.(v)
                @test all(inf(wi[i]) <= exact[i] <= sup(wi[i]) for i = 1:k)
                @test maximum(radius.(wi)) < 1e-12
                @test all(radius(wi[i]) <= 2gamma(Float64, n) * Float64(exact[i]) + 1e-300 for i = 1:k)
            end
        end
    end
    @testset "summation = :sliding is gone" begin
        @test_throws ArgumentError UniformKernelUlamPeriodic(Ulam(64), 3; summation = :sliding)
        @test_throws ArgumentError UniformKernelUlamReflecting(Ulam(64), 3; summation = :sliding)
    end

    @testset "scratch buffers carry the bound type" begin
        # The scratch used to be fixed to Vector{Float64}, which boxed every access and
        # would silently narrow a BigFloat input.
        B = Ulam(64)
        @test eltype(UniformKernelUlamPeriodic(B, 3).scratch_ext) === Float64
        @test eltype(UniformKernelUlamPeriodic(BigFloat, B, 3).scratch_ext) === BigFloat
        setprecision(256) do
            K = UniformKernelUlamPeriodic(BigFloat, B, 3)
            v = [BigFloat(1) / BigFloat(i) for i = 1:64]
            @test precision((K*copy(v))[1]) == 256
        end
    end

    @testset "directed rounding is the package's own, and reaches BigFloat" begin
        # FastRounding defines these for Float32/Float64 only. The package now
        # owns them, delegating for those two and using setrounding for
        # BigFloat, so that error bounds are not stuck at double precision.
        import RigorousInvariantMeasures: ⊕₊, ⊕₋, ⊖₊, ⊖₋, ⊗₊, ⊗₋, ⊘₊, ⊘₋
        # reached through the package, since FastRounding is not a test dependency
        FastRounding = RigorousInvariantMeasures.FastRounding

        for s in (:⊕₊, :⊖₋, :⊗₊, :⊘₊, :⊗₀)
            @test parentmodule(getfield(RigorousInvariantMeasures, s)) ===
                  RigorousInvariantMeasures
        end

        # Float32 and Float64 must still be exactly what FastRounding gives.
        for (op, name) in ((⊕₊, :⊕₊), (⊖₋, :⊖₋), (⊗₊, :⊗₊), (⊘₊, :⊘₊))
            fr = getfield(FastRounding, name)
            for (x, y) in ((1.0, 0.1), (-3.25, 7.0), (1.0f0, 0.1f0))
                @test op(x, y) === fr(x, y)
            end
        end

        # BigFloat must round in the stated direction, and bracket the exact value.
        setprecision(BigFloat, 64) do
            x, y = BigFloat(1), BigFloat(3)
            @test ⊘₊(x, y) != ⊘₋(x, y)
            @test Rational{BigInt}(⊘₊(x, y)) >= 1 // 3
            @test Rational{BigInt}(⊘₋(x, y)) <= 1 // 3
            a, b = BigFloat(1), eps(BigFloat) / 4
            @test ⊕₊(a, b) > a          # rounds away from a
            @test ⊕₋(a, b) == a
            @test ⊗₊(x, y) >= 3 && ⊗₋(x, y) <= 3
            @test ⊖₊(x, y) >= -2 && ⊖₋(x, y) <= -2
        end
    end

    @testset "gamma is an upper bound at BigFloat too" begin
        # FastRounding covers Float32/Float64 only, so gamma could not run at
        # BigFloat; MPFR honours setrounding, which Julia dropped for Float64.
        setprecision(BigFloat, 256) do
            for n in (13, 105, 6555)
                for T in (Float64, BigFloat)
                    u = Rational{BigInt}(eps(T))
                    exact = (n * u) / (1 - n * u)
                    @test Rational{BigInt}(gamma(T, n)) >= exact
                end
            end
        end
    end

    @testset "kernels do not allocate per entry" begin
        k = 4096
        B = Ulam(k)
        v = edge_heavy(k)
        for K in (UniformKernelUlamPeriodic(B, 102), UniformKernelUlamReflecting(B, 102))
            K * copy(v)                       # warm up
            allocated = @allocated K * copy(v)
            @test allocated < 20 * k          # a few vectors, not k of them
        end
    end

end
