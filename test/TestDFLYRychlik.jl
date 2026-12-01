using RigorousInvariantMeasures, IntervalArithmetic, Test
import RigorousInvariantMeasures: inverse_derivative

# The drill map at Λ = 3 (Boyarsky–Góra §13.3), with 1/T' in closed form on each branch; both
# vanish at the square-root singularities x = 0 and x = 1/4.
struct TestDrillL <: Function end
struct TestDrillR <: Function end
(::TestDrillL)(y) = y + 1 - interval(3) / 2 * sqrt(8y / 3)
(::TestDrillR)(z) = z + interval(1) / 2 - interval(3) / 2 * sqrt((4z - 1) / 3)
inverse_derivative(::TestDrillL, y) = -sqrt(2y) / (sqrt(interval(3)) - sqrt(2y))
inverse_derivative(::TestDrillR, z) = (r = sqrt((4z - 1) / 3); -r / (1 - r))

@testset "dfly_rychlik" begin
    # on a full-branch map it is close to the classical pair
    D = mod1_dynamic(x -> 2x)
    @test dfly_rychlik(VarInterval, L1, D).A == 0.5
    D = mod1_dynamic(x -> 4x + 0.01 * RigorousInvariantMeasures.sinpi(8x))
    c, r = dfly(VarInterval, L1, D), dfly_rychlik(VarInterval, L1, D)
    @test c.A <= r.A < c.A + 0.02 && r.B < 1

    # the drill map on its invariant interval J = [5/4 - √(3/2), 3/4], rescaled to [0, 1]
    T = PwMap([TestDrillL(), TestDrillR()], [interval(0), interval(1) / 4, interval(1)])
    a = interval(5) / 4 - sqrt(interval(3) / 2); b = interval(3) / 4
    Ta = (TestDrillL()(a) - a) / (b - a)
    J = rescale(T, a, b; y_endpoints = [Ta interval(0); interval(1) interval(0)])
    @test_throws DomainError dfly_rychlik(VarInterval, L1, J)              # T'(3/4) = -0.2247
    @test_throws DomainError dfly_rychlik(VarInterval, L1, (J ∘ J).E; base = J)
    J4 = (((J ∘ J) ∘ J) ∘ J).E
    @test length(J4.branches) == 16
    r20 = dfly_rychlik(VarInterval, L1, J4; base = J, pieces = (20,))
    r40 = dfly_rychlik(VarInterval, L1, J4; base = J, pieces = (40,))
    @test 0.96 < r20.A < 0.967 && r20.B < 80
    @test 0.90 < r40.A < 0.903 && r40.B < 145
    # an image outside J is refused
    @test_throws ArgumentError rescale(T, a, b; y_endpoints = [Ta interval(0); interval(1.5) interval(0)])
end

struct TestCusp <: Function end
(::TestCusp)(x) = x + sqrt(interval(2)) * (x - interval(1) / 2) * sqrt(abs(x - interval(1) / 2))
RigorousInvariantMeasures.inverse_derivative(::TestCusp, x) =
    1 / (1 + interval(3) / 2 * sqrt(interval(2)) * sqrt(abs(x - interval(1) / 2)))
struct TestBadInverse <: Function end
(::TestBadInverse)(x) = 2x
RigorousInvariantMeasures.inverse_derivative(::TestBadInverse, x) = error("not available")

@testset "Rychlik and the classical pair: the refusals" begin
    i = interval
    # 1/T' of x ↦ √x is 2√x: the default inverse_derivative differentiates √x at 0 and fails
    @test_throws r"1/T' cannot be evaluated" RigorousInvariantMeasures._rychlik_pairs(
        PwMap([x -> sqrt(x)], [i(0), i(1)]))
    # the same on a piece: the default inverse_derivative of a branch with a cusp at 1/2
    Cusp0 = x -> x + sqrt(i(2)) * (x - i(1) / 2) * sqrt(abs(x - i(1) / 2))
    @test_throws r"1/T' cannot be evaluated" RigorousInvariantMeasures._rychlik_pairs(
        PwMap([Cusp0], [i(0), i(1)]); pieces = (10,))
    # with 1/T' given in closed form, (1/T')' has no certified sign and no bound on the piece
    # around the cusp at 1/2
    @test_throws r"neither the sign nor a bound" RigorousInvariantMeasures._rychlik_pairs(
        PwMap([TestCusp()], [i(0), i(1)]); pieces = (10,))
    # an error other than a DomainError from inverse_derivative is not rewritten
    @test_throws ErrorException RigorousInvariantMeasures._rychlik_pairs(
        PwMap([TestBadInverse(), x -> 2x - 1], [i(0), i(1) / 2, i(1)]))

    # one non-full branch: the classical pair needs 2λ < 1, here λ = 2
    @test_throws DomainError dfly(VarInterval, L1, PwMap([x -> i(1) / 2 + x / 2], [i(0), i(1)]))

    # W{1,1} is the variation on the interval: the same numbers under the other name
    D = PwMap([x -> 3x, x -> 3x - 1, x -> 3x - 2], [i(0), i(1) / 3, i(2) / 3, i(1)])
    cv = dfly(VarInterval, L1, D)
    for N in (W{1,1}, W{1,1}())
        cw = dfly(N, L1, D)
        @test cw.strong == W{1,1} && cw.A == cv.A && cw.B == cv.B
    end
end
