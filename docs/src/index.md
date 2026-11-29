# RigorousInvariantMeasures.jl

A [Julia](http://julialang.org) package which implements a flexible scheme to approximate rigorously invariant measures of dynamical systems.

The package is under active development, with periodic releases.

## Installation

RigorousInvariantMeasures.jl is a registered package, and is installed from the Julia REPL by
typing `]` to enter the package mode and then

```
pkg> add RigorousInvariantMeasures
```

## A first example

```julia
using RigorousInvariantMeasures
D = mod1_dynamic(x -> 4x + 0.01RigorousInvariantMeasures.sinpi(8x))
B = Ulam(1024)
Q = DiscretizedOperator(B, D)
norms = powernormbounds(B, D; Q = Q)
w = invariant_vector(B, Q)
distance_from_invariant(B, D, Q, w, norms)
```

The dynamic `D` is ``f(x) = 4x + 0.01\sin(8\pi x)`` reduced modulo 1, and `B` is the Ulam
basis on a partition of ``[0, 1]`` into 1024 intervals of equal length. `Q` is the
discretized transfer operator, [`powernormbounds`](@ref) computes upper bounds for the
``L^1`` norms of the powers of `Q` restricted to the vectors of average zero,
[`invariant_vector`](@ref) computes a non-rigorous approximation `w` of the invariant
density, and [`distance_from_invariant`](@ref) returns an upper bound for the ``L^1``
distance between `w` and the density of the absolutely continuous invariant measure of `D`.
The term ``\sin(8\pi x)`` is written as `RigorousInvariantMeasures.sinpi(8x)` so that
``f(1) = 4`` exactly; the name is qualified because `Base` also exports `sinpi`.

The [user guide](userguide.md) goes through the same steps for a different map and basis,
and adds the coarse-fine estimates; the [examples](examples.md) are longer scripts.

```@contents
Pages = ["background.md", "userguide.md", "examples.md"]
Depth = 1
```

## Citing

If you find this package useful, please cite the papers
[GalatoloEtAl2023](@cite) and [GalatoloNisoli2014](@cite).

## License

RigorousInvariantMeasures is licensed under the MIT license; see
[LICENSE](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/main/LICENSE) for the full license text.
