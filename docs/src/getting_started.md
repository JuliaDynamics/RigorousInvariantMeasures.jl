# Getting started

Install the package from the Julia REPL, in package mode (`]`):

```
pkg> add RigorousInvariantMeasures
```

A first computation: an upper bound for the ``L^1`` distance between a computed density and
the invariant density of ``f(x) = 4x + 0.01\sin(8\pi x) \bmod 1``, on the Ulam basis of 1024
intervals.

```julia
using RigorousInvariantMeasures
D = mod1_dynamic(x -> 4x + 0.01RigorousInvariantMeasures.sinpi(8x))
B = Ulam(1024)
Q = DiscretizedOperator(B, D)
norms = powernormbounds(B, D; Q = Q)
w = invariant_vector(B, Q)
distance_from_invariant(B, D, Q, w, norms)
```

The three tutorials go through this computation and its variants:

- [The Ulam basis](tutorial_ulam.md): the steps above one by one, and the coarse-fine scheme;
- [The hat basis and the coarse-fine scheme](userguide.md): the same with piecewise linear
  functions;
- [The Fourier basis](tutorial_fourier.md): an analytic map of the circle, with the
  power-norm and the resolvent routes.
