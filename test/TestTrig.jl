@testset "Trig" begin

    using RigorousInvariantMeasures
    using IntervalArithmetic

    @test RigorousInvariantMeasures.sinpi(0) == 0
    @test RigorousInvariantMeasures.sinpi(1) == 0
    @test RigorousInvariantMeasures.sinpi(2) == 0

    @test RigorousInvariantMeasures.cospi(0) == 1
    @test RigorousInvariantMeasures.cospi(1) == -1
    @test RigorousInvariantMeasures.cospi(2) == 1

    @test RigorousInvariantMeasures.find_quadrantspi(0.0) == [0.0, 0.0]
    @test RigorousInvariantMeasures.find_quadrantspi(0.7) == [1.0, 1.0]
    @test RigorousInvariantMeasures.find_quadrantspi(1.1) == [2.0, 2.0]
    @test RigorousInvariantMeasures.find_quadrantspi(1.7) == [3.0, 3.0]
    @test RigorousInvariantMeasures.find_quadrantspi(2.0) == [4.0, 4.0]

    @test isequal_interval(RigorousInvariantMeasures.sinpi(interval(0, 2)), interval(-1, 1))
    @test isequal_interval(RigorousInvariantMeasures.sinpi(interval(0, 1)), interval(0, 1))
    @test isequal_interval(RigorousInvariantMeasures.sinpi(interval(1, 2)), interval(-1, 0))

    @test isequal_interval(RigorousInvariantMeasures.cospi(interval(0, 2)), interval(-1, 1))
    @test isequal_interval(RigorousInvariantMeasures.cospi(interval(0, 1)), interval(-1, 1))
    @test isequal_interval(RigorousInvariantMeasures.cospi(interval(0, 0.5)), interval(0, 1))
    @test isequal_interval(RigorousInvariantMeasures.cospi(interval(0.5, 1)), interval(-1, 0))


    # Enclosure on intervals in every pair of quadrants: the result contains sinpi and cospi
    # at a fine sample of the argument (evaluated in BigFloat), and its ends are attained up
    # to rounding (at an endpoint of the argument or at an extremum ±1 it contains).
    S, C = RigorousInvariantMeasures.sinpi, RigorousInvariantMeasures.cospi
    function attained(F, G, a, b)
        I = F(interval(a, b))
        xs = range(big(a), big(b); length = 2001)
        vals = G.(xs)
        crit = [k / 2 for k = floor(Int, 2a)-1:ceil(Int, 2b)+1 if a <= k / 2 <= b]
        ext = [G.(big.([a, b])); G.(big.(crit))]
        return all(in_interval.(vals, I)) &&
               abs(inf(I) - minimum(ext)) < 1e-14 && abs(sup(I) - maximum(ext)) < 1e-14
    end
    for (a, b) in ((0.1, 0.3), (0.6, 0.8), (1.1, 1.3), (1.6, 1.8),  # one quadrant
                   (-0.3, 0.2), (0.7, 1.2), (1.6, 2.3), (1.2, 1.7), # 3→0, 1→2, 2→3
                   (0.1, 0.7), (-0.2, 1.2), (0.2, 1.4),            # crosses a maximum of sin
                   (0.6, 1.7), (1.2, 2.3), (0.7, 1.8),             # crosses a minimum of sin
                   (0.1, 1.7), (1.2, 2.7), (-0.4, 1.3), (0.4, 1.9), (0.1, 1.95))  # crosses both
        @test attained(S, Base.sinpi, a, b)
        @test attained(C, Base.cospi, a, b)
    end

    # the whole range [-1, 1]: an interval wider than 2, one spanning more than four
    # quadrants, and one in a single quadrant modulo 4 but more than 1 wide
    for I in (interval(0, 2.5), interval(-0.6, 1.95), interval(0.1, 2.05), interval(0.6, 2.55))
        @test isequal_interval(S(I), interval(-1, 1))
        @test isequal_interval(C(I), interval(-1, 1))
    end

    # an empty interval stays empty; a thin interval at an integer gives exactly 0 for sinpi
    @test isempty_interval(S(emptyinterval()))
    @test isempty_interval(C(emptyinterval()))
    @test isequal_interval(S(interval(3.0)), interval(0))
    @test isequal_interval(C(interval(0.5)), interval(0))

    using TaylorSeries

    x = Taylor1([0.0, 1.0], 1)
    y = Taylor1([0.0, π], 1)

    @test RigorousInvariantMeasures.sinpi(x) == y

    y = Taylor1([1.0, 0, 0], 1)
    @test RigorousInvariantMeasures.cospi(x) == y

end
