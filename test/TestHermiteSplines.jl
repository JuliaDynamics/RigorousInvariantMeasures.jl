using RigorousInvariantMeasures, IntervalArithmetic, TaylorSeries, Test, Random
const IAH = IntervalArithmetic

@testset "Hermite splines, L_k and the Koopman operator" begin
    # a: the truth, an enclosure at 512 bits; b: a computed enclosure, of any float type
    tobig(x::Interval) = interval(BigFloat, IAH.inf(x), IAH.sup(x))
    contains_truth(a, b) = issubset_interval(a, tobig(b))
    meets(a, b) = !isempty_interval(intersect_interval(tobig(a), tobig(b)))

    setprecision(BigFloat, 256) do
        for FT in (Float64, BigFloat)
            @testset "$FT" begin
                one_ = interval(FT, 1)
                # widths of the computed jets: in Float64 the third derivative of the
                # interpolant carries the width of the nodal values times about 1e6 at n = 16
                tol = FT == Float64 ? 1e-7 : 1e-60
                c = one_ / interval(FT, 10)
                twopi = 2 * interval(FT, π)
                # T(x) = 2x + sin(2πx)/10 and u = 1/T'; the map through RIM's sinpi, exact at
                # the integers, so that T(0) and T(1) are thin as mod1_dynamic needs
                perturbed(x) = 2x + RigorousInvariantMeasures.sinpi(2x) / 10
                invder(x) = 1 / (2 + c * twopi * cos(twopi * x))
                Dp = mod1_dynamic(perturbed; full_branch = true, T = FT, circle_smoothness = :ω)
                Dd = mod1_dynamic(x -> 2x; full_branch = true, T = FT, circle_smoothness = :ω)
                # a smooth periodic function, and the nodal jets of a function on n uniform nodes
                trig(x) = cos(twopi * x) + sin(2 * twopi * x) / 2
                nodal_jets(h, n, m) = [h(Taylor1([interval(FT, i) / interval(FT, n), one_], m))[j]
                                       for i = 0:(n-1), j = 0:m]

                @testset "doubling map, s = 1: L_k s = 2^(1-k)" begin
                    n, m = 8, 3
                    s = HermiteSpline([j == 0 ? one_ : interval(FT, 0) for i = 1:n, j = 0:m])
                    for k = 0:3
                        L = transfer_spline(Dd, s; power = k)
                        @test all(in_interval(2.0^(1 - k), L.J[i, 1]) for i = 1:n)
                        @test all(in_interval(0, L.J[i, j]) for i = 1:n, j = 2:(m+1))
                        @test all(IAH.diam(x) < (FT == Float64 ? 1e-14 : 1e-70) for x in L.J)
                    end
                end

                @testset "L_k s against transfer_jet of u^(k-1) s" begin
                    n, m = 16, 3
                    s = HermiteSpline(nodal_jets(trig, n, m))
                    for k = 1:3
                        L = transfer_spline(Dp, s; power = k)
                        for i = 1:n
                            R = transfer_jet(Dp, x -> invder(x)^(k - 1) * s(x), s.nodes[i], m)
                            @test all(meets(L.J[i, j+1], R[j]) for j = 0:m)
                        end
                        @test maximum(IAH.diam, L.J) < tol
                    end
                    @test_throws ArgumentError transfer_jet(Dp, trig, 0.3, 2; power = -1)
                end

                @testset "reproduction of polynomials of degree 2m + 1" begin
                    Random.seed!(1)
                    for (n, m) in ((5, 1), (8, 3))
                        a = rand(-3:3, 2m + 2)
                        poly(x) = sum(interval(FT, a[q+1]) * x^q for q = 0:(2m+1))
                        s = HermiteSpline(nodal_jets(poly, n, m))
                        # the last cell joins x_{n-1} to 1 ~ 0 and does not reproduce the polynomial
                        for y in rand(50) .* ((n - 1) / n)
                            truth = setprecision(BigFloat, 512) do
                                t = Taylor1([interval(BigFloat, y), interval(BigFloat, 1)], 2m + 1)
                                sum(interval(BigFloat, a[q+1]) * t^q for q = 0:(2m+1))
                            end
                            Js = hermite_jet(s, y, 2m + 1)
                            @test all(contains_truth(truth[j], Js[j]) for j = 0:(2m+1))
                        end
                    end
                    # orders above m are refused at a node
                    s = HermiteSpline(nodal_jets(trig, 4, 2))
                    @test_throws ArgumentError hermite_jet(s, 0.25, 3)
                end

                @testset "project = :mid" begin
                    n, m = 16, 3
                    s = HermiteSpline(nodal_jets(trig, n, m))
                    for (Ji, (Sm, rad)) in ((transfer_spline(Dp, s; power = 2),
                                             transfer_spline(Dp, s; power = 2, project = :mid)),
                                            (koopman_spline(Dp, s),
                                             koopman_spline(Dp, s; project = :mid)))
                        Jv = Ji.J
                        @test all(IAH.isthin, Sm.J)
                        @test all(issubset_interval(Sm.J[i], Jv[i]) for i in eachindex(Jv))
                        @test all(r -> r >= 0, rad)
                        @test all(rad[i] >= IAH.radius(Jv[i]) for i in eachindex(Jv))
                        @test all(issubset_interval(Jv[i], Sm.J[i] + interval(FT, -rad[i], rad[i]))
                                  for i in eachindex(Jv))
                    end
                    @test_throws ArgumentError transfer_spline(Dp, s; project = :other)

                    # ten midpoint iterations of L: the largest radius at each step
                    r = Float64[]
                    t = s
                    for _ = 1:10
                        t, rad = transfer_spline(Dp, t; project = :mid)
                        push!(r, Float64(maximum(rad)))
                    end
                    @info "$FT: largest jet radius at each of 10 midpoint steps of L" r
                    @test maximum(r) <= 10 * r[1]
                end

                @testset "koopman_spline against the chain rule" begin
                    n, m = 16, 2
                    s = HermiteSpline(nodal_jets(trig, n, m))
                    K = koopman_spline(Dp, s)
                    for i = 1:n
                        x = s.nodes[i]
                        d1 = 2 + c * twopi * cos(twopi * x)
                        d2 = -c * twopi^2 * sin(twopi * x)
                        a = hermite_jet(s, perturbed(x), 2)
                        @test meets(K.J[i, 1], a[0])
                        @test meets(K.J[i, 2], a[1] * d1)
                        @test meets(K.J[i, 3], a[2] * d1^2 + a[1] * d2 / 2)
                    end
                    @test maximum(IAH.diam, K.J) < tol
                    D0 = mod1_dynamic(perturbed; full_branch = true, T = FT)
                    @test_throws ArgumentError koopman_spline(D0, s)
                end
            end
        end
    end
end
