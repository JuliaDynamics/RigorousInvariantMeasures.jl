using Symbolics, RigorousInvariantMeasures, IntervalArithmetic, Test

const HDFW = Base.get_extension(RigorousInvariantMeasures, :SymbolicsExt)

# L^n f(x) = sum over the preimages y of T^n of f(y)/(T^n)'(y), in Float64, for an increasing
# full-branch map of [0,1] with lift `lift` on [0,1], lift(0) = 0, lift(1) = d; preimages by
# bisection. Only a numerical check of the certified constants, not a certificate.
function _pushforward_float(lift, dlift, d, f, x, n)
    n == 0 && return f(x)
    s = 0.0
    for b = 0:d-1
        lo, hi = 0.0, 1.0
        for _ = 1:60
            m = (lo + hi) / 2
            lift(m) < x + b ? (lo = m) : (hi = m)
        end
        y = (lo + hi) / 2
        s += _pushforward_float(lift, dlift, d, f, y, n - 1) / dlift(y)
    end
    return s
end

lanford_lift(x) = 2x + x * (1 - x) / 2
lanford_dlift(x) = 2 + (1 - 2x) / 2

@testset "Weighted operators L_k" begin
    @testset "linear doubling map" begin
        D = mod1_dynamic(x -> 2x)
        p = HDFW.dfly_coefficient_matrix(D, 2)
        c = weighted_operator_constants(p; periodic = true)
        @test sup(c.λ) == 0.5
        @test sup(c.B) == 0
        @test isequal_interval(c.C, interval(1.0))
        @test sup(max_entropy_derivative_bound(p, 2, Inf, 3; periodic = true)) == 1 / 8
        # L_0: (L_0 f)' = L_1 f', so c_{1,0} = 0 and c_{1,1} = 1; c_{0,0} = sup T' = 2
        p0 = HDFW.dfly_coefficient_matrix(D, 2; start = 0)
        @test p0[1, 1] ≈ 2
        @test p0[2, 1] == 0
        @test p0[2, 2] ≈ 1
    end

    @testset "start = 0 symbolic expansion" begin
        # (L_0 f)'' = L_2 f'' + L_1(f' D): no term in f
        mons = HDFW.dfly_monomials(2; start = 0)
        @test all(t.i >= 1 for t in mons)
        @test any(t.i == 2 && t.n == 2 && t.coeff == 1 for t in mons)
        # start = 1 is the default and unchanged
        @test HDFW.dfly_monomials(2) == HDFW.dfly_monomials(2; start = 1)
    end

    D = mod1_dynamic(lanford_lift)
    p = HDFW.dfly_coefficient_matrix(D, 3)

    @testset "constants for the Lanford map" begin
        c = weighted_operator_constants(p; periodic = false)
        @test sup(c.λ) == p[2, 2]
        @test isapprox(sup(c.C), 1 + p[2, 1] / (1 - p[2, 2]); rtol = 1e-12)
        @test isequal_interval(c.Cl(1), interval(1.0))
        @test sup(c.Cl(2)) <= sup(c.C)
        # the L^infty bound against L^n 1 on a grid
        for n in (1, 3, 6)
            mx = maximum(_pushforward_float(lanford_lift, lanford_dlift, 2, x -> 1.0, x, n)
                         for x in range(0, 1; length = 101))
            @test mx <= sup(c.C)
        end
    end

    @testset "lk_array" begin
        c = weighted_operator_constants(p; periodic = false)
        for l in (1, 2, Inf)
            Cl = c.Cl(l)
            e = lk_array(p, c.λ, Cl, 3)
            @test all(isequal_interval(e[j+1, j+1], Cl) for j = 0:3)
            # j = 1: e_{1,0} = C_l^3 p_{1,0}/(1 - λ)
            @test isapprox(sup(e[2, 1]), sup(Cl^3 * interval(p[2, 1]) / (1 - c.λ)); rtol = 1e-12)
            @test all(sup(e[j+1, r+1]) == 0 for j = 0:3 for r = j+1:3)
        end
    end

    @testset "wk1_hk_constants" begin
        for k in (2, 3), onestep in (true, false)
            w = [100.0^(k - 1 - r) for r = 0:k-1]
            r = wk1_hk_constants(p, k, w; periodic = false, onestep = onestep)
            @test sup(r.A) < 1
            b = onestep ? [p[k+1, i+1] for i = 0:k-1] : sup.(r.b)
            @test sup(r.Bw) >= sqrt(sum(b[i]^2 / w[i] for i = 1:k)) * (1 - 1e-12)
            # M_w is finite and at least the largest diagonal entry of E
            @test isfinite(sup(r.Mw))
            @test sup(r.Mw) >= maximum(sup(r.E[j, j]) for j = 1:k) * (1 - 1e-12)
        end
        @test_throws ArgumentError wk1_hk_constants(p, 2, [1.0]; periodic = false)
        @test_throws ArgumentError wk1_hk_constants(p, 2, [1.0, 0.0]; periodic = false)
    end

    @testset "max_entropy_derivative_bound" begin
        @test isapprox(sup(max_entropy_derivative_bound(p, 2, 1, 4; periodic = false)), 1 / 16;
                       rtol = 1e-12)
        @test_throws ArgumentError max_entropy_derivative_bound(p, 1, 1, 1; periodic = false)
    end
end
