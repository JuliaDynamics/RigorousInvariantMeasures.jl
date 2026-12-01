# Defining a dynamic

A one-dimensional map is a [`PwMap`](@ref): a list of monotone branches on the intervals
between consecutive endpoints.

```julia
using RigorousInvariantMeasures, IntervalArithmetic
D = PwMap([x -> 2.5x, x -> 4x - 1, x -> 4x - 2, x -> 4x - 3],
          [interval(0), interval(0.25), interval(0.5), interval(0.75), interval(1)])
```

The branches are evaluated on intervals, so they must accept an `Interval` argument; the
endpoints may be numbers or intervals, and their type sets the precision of the dynamic (see
the docstring of [`PwMap`](@ref)). A third argument gives the images of the endpoints when
they are not those of the branch functions.

A map of the circle given by one increasing function is built by [`mod1_dynamic`](@ref):

```julia
D = mod1_dynamic(x -> 2x + 0.5x * (1 - x))
```

Write trigonometric terms with `RigorousInvariantMeasures.sinpi` and
`RigorousInvariantMeasures.cospi`, which return exact values at the integers (see
[`RigorousInvariantMeasures.sinpi`](@ref)).

Two dynamics are composed with `∘`; `D ∘ D ∘ D` is the third iterate, whose transfer
operator is the cube of that of `D`. The package also defines `BZ()`, `Lorenz()` and
`FastLorenz()` (see [Dynamics](Dynamic.md)).
