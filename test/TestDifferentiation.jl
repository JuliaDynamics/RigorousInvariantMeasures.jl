using Test
using IntervalArithmetic
using RigorousInvariantMeasures

@testset "Differentiation Interface" begin

    f = x -> x^3
    @test value_derivative_and_second_derivative(f, 2.0) == (8, 12, 12)
    @test all(
        isequal_interval.(
            value_derivative_and_second_derivative(f, interval(1, 2)),
            (@interval(1, 8), @interval(3, 12), @interval(6, 12)),
        ),
    )
    @test value_and_derivative(f, 2.0) == (8, 12)
    @test all(
        isequal_interval.(
            value_and_derivative(f, interval(1, 2)),
            (@interval(1, 8), @interval(3, 12)),
        ),
    )

    g = @define_with_derivatives x -> 31 x -> 42 x -> 67
    @test value_derivative_and_second_derivative(g, interval(2, 4)) == (31, 42, 67)
    @test value_and_derivative(g, interval(1, 2)) == (31, 42)

end

@testset "Differentiation Interface: derived quantities" begin
    f = x -> x^3 + 2x
    # f' = 3x² + 2, f'' = 6x, at x = 2: 14 and 12
    @test derivative(f, 2.0) == 14
    @test derivative(f)(2.0) == 14
    @test second_derivative(f, 2.0) == 12
    @test second_derivative(f)(2.0) == 12
    @test derivative_and_second_derivative(f, 2.0) == (14, 12)
    @test derivative_and_second_derivative(f)(2.0) == (14, 12)
    @test inverse_derivative(f, 2.0) == 1 / 14
    @test inverse_derivative(f)(2.0) == 1 / 14
    @test distortion(f, 2.0) == 12 / 14^2
    @test distortion(f)(2.0) == 12 / 14^2

    # on an interval each is an enclosure of the exact value at every point of it
    I = interval(1, 2)
    xs = range(1, 2; length = 101)
    @test all(in_interval(3x^2 + 2, derivative(f, I)) for x in xs)
    @test all(in_interval(6x, second_derivative(f, I)) for x in xs)
    @test all(in_interval(1 / (3x^2 + 2), inverse_derivative(f, I)) for x in xs)
    @test all(in_interval(6x / (3x^2 + 2)^2, distortion(f, I)) for x in xs)

    # the macro overrides every derivative function for the new function, and nothing else
    g = @define_with_derivatives x -> x^2 x -> 2x x -> 2
    @test derivative(g, 3.0) == 6
    @test second_derivative(g, 3.0) == 2
    @test derivative_and_second_derivative(g, 3.0) == (6, 2)
    @test distortion(g, 3.0) == 2 / 36
    check_derivatives(g, 0.3)

    # check_derivatives throws on a wrong second derivative and on a wrong first derivative
    h = @define_with_derivatives x -> x^2 x -> 2x x -> 3
    @test_throws AssertionError check_derivatives(h, 0.3)
    k = @define_with_derivatives x -> x^2 x -> x x -> 2
    @test_throws AssertionError check_derivatives(k, 0.3)
end
