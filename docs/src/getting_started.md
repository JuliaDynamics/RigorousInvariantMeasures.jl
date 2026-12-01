# Getting started

Install the package from the Julia REPL, in package mode (`]`):

```
pkg> add RigorousInvariantMeasures
```

## A first computation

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

## Where to go next

- [The hat basis and the coarse-fine scheme](userguide.md) goes through the same steps
  with another basis and carries the norms from a coarse partition to a fine one.
- [Choosing a basis](choosing_basis.md) lists the bases and the norms they work in.
- [Maps with noise](noise.md) does the same for a map with additive noise.
- The [examples](examples.md) are longer scripts, one page each.
