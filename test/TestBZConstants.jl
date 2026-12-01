using RigorousInvariantMeasures, IntervalArithmetic, Test
using RigorousInvariantMeasures: bz_constants, bz_constants_stored

@testset "BZ constants" begin
    r = bz_constants()
    @test r.certified                       # the Krawczyk operator maps the box into its interior
    s = bz_constants_stored()
    @test issubset_interval(r.b, s.B)       # the B of BZ() contains the certified b
    @test in_interval(mid(s.A), r.A) && in_interval(mid(s.C), r.C)
end
