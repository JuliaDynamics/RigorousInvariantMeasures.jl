using RigorousInvariantMeasures
using IntervalArithmetic

@testset "Fourier assembler: Adjoint" begin
    B = RigorousInvariantMeasures.FourierAdjoint(128, 1024)
    @test length(B) == 257
    @test lastindex(B) == 257

    v = zeros(128)

    G(x) = 2 * x

    P = RigorousInvariantMeasures.assemble(B, G)

    real_P = real.(P)

    M = zeros(257, 257)
    M[1, 1] = 1.0

    for i = 2:129
        if (i - 1) % 2 == 0
            M[(i-1)÷2+1, i] = 1.0
        end
    end
    for i = 1:128
        if i % 2 == 0
            M[257-(i÷2)+1, 257-i+1] = 1.0
        end
    end

    @test all(in_interval.(M, real_P))

    D = mod1_dynamic(x -> 2 * x)

    P = RigorousInvariantMeasures.assemble(B, D)

    @test all(in_interval.(M, real_P))

end

@testset "FourierAdjoint: norm constants" begin
    p = RigorousInvariantMeasures.FourierPoints(64, Float64)
    K = 8
    B = RigorousInvariantMeasures.FourierAdjoint(p, K)
    @test sprint(show, B) == "FourierAdjoint on 64 points, freq 8, strong=Cω(), weak=L2()"
    @test strong_norm(B) == Cω() && weak_norm(B) == L2 && aux_norm(B) == L1

    # Cω, η = 0.1: Σ_{|j|≤K} |c_j| e^{2πη|j|} ≤ (Σ_{|j|≤K} e^{4πη|j|})^{1/2} ‖c‖₂ by
    # Cauchy-Schwarz, and strong_weak_bound is that square root
    λ = 4 * big(pi) * big"0.1"
    exact = sqrt(1 + 2 * sum(exp(λ * j) for j = 1:K))
    M = RigorousInvariantMeasures.strong_weak_bound(B)
    @test M >= exact && M <= exact * (1 + 1e-12)
    c = randn(2K + 1)
    js = [0:K; -K:-1]
    @test sum(abs(c[i]) * exp(2π * 0.1 * abs(js[i])) for i in eachindex(c)) <= M * sqrt(sum(abs2, c))
    # the tail Σ_{|j|>K} e^{-2πη|j|} of the unit ball
    tail = 2 * sum(exp(-2 * big(pi) * big"0.1" * j) for j = K+1:2000)
    @test RigorousInvariantMeasures.aux_normalized_projection_error(B) >= tail
    @test RigorousInvariantMeasures.aux_normalized_projection_error(B) <= tail * (1 + 1e-12)

    # W{2,1}: Σ_{j≤2} ‖v^{(j)}‖₁ ≤ Σ_{j≤2} (2πK)^j ‖v‖₂ on trigonometric polynomials of degree K
    BW = RigorousInvariantMeasures.FourierAdjoint(p, K, W{2,1}(), L2())
    MW = RigorousInvariantMeasures.strong_weak_bound(BW)
    @test MW >= 1 + 2π * K + (2π * K)^2 && MW <= (1 + 2π * K + (2π * K)^2) * (1 + 1e-14)
    # the weighted seminorm Σ_{j≥1} a_j ‖v^{(j)}‖₁ has no zeroth-order term
    a = WeightedSobolev(2, [0.5, 1.0])
    BA = RigorousInvariantMeasures.FourierAdjoint(K, 64, a)
    MA = RigorousInvariantMeasures.strong_weak_bound(BA)
    @test MA >= 0.5 * 2π * K + (2π * K)^2 && MA <= (0.5 * 2π * K + (2π * K)^2) * (1 + 1e-14)
    @test_throws ArgumentError RigorousInvariantMeasures.FourierAdjoint(K, 64, WeightedSobolev(1, [1.0]))
    @test RigorousInvariantMeasures.aux_normalized_projection_error(BA) ==
          RigorousInvariantMeasures.weak_projection_error(BA)

    # the adjoint dual of x ↦ 2x: node j carries ϕ(2 p_j)
    dual = RigorousInvariantMeasures.Dual(B, x -> 2x; ϵ = 0.0, max_iter = 0)
    vals = RigorousInvariantMeasures.eval_on_dual(B, dual, x -> x^2)
    @test all(issubset_interval((2 * p[j])^2, vals[j]) for j in eachindex(p))
end
