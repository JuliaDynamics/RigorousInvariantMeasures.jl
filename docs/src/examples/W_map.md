# The W map

```@raw html
<!-- source: examples/W_map.jl sha256: ae5b5427142bf00754e186cb9b2121c73249f131c10cd81d7a5dca62752d9cc4 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:13 UTC, in 4.3 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/W_map.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/W_map.jl), SHA-256 `ae5b5427142bf00754e186cb9b2121c73249f131c10cd81d7a5dca62752d9cc4`.


A family of piecewise linear maps of `[0, 1]` with four branches, shaped like a W: the two outer
branches are full, with slope ``\mp 4``, and the two inner ones have slope ``\pm(2 + ε)`` and
meet at ``x = 1/2``, where the map takes the value ``1/2 + ε/4``. The inner branches are not
full, so the Lasota-Yorke constants are those of a map with non-full branches.

    julia --project=examples examples/W_map.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

Wmap(ε) = PwMap([x -> 1 - 4x,
              x -> (2 + ε) * (x - 1 / 4),
              x -> 1 / 2 + ε / 4 - (2 + ε) * (x - 1 / 2),
              x -> 4 * (x - 3 / 4)],
             [0, 1 / 4, 1 / 2, 3 / 4, 1])

E1, E2 = Wmap(0.1), Wmap(0.11)
B = Ulam(1024)
````

````
RigorousInvariantMeasures.Ulam{RigorousInvariantMeasures.VarInterval, RigorousInvariantMeasures.L1, LinRange{Float64, Int64}}(LinRange{Float64}(0.0, 1.0, 1025))
````

The a priori bound on the variation of the invariant density, from the Lasota-Yorke
inequality of each map:

````julia
dfly(VarInterval, L1, E1), dfly(VarInterval, L1, E2)
````

````
(DFLYCoefficients(RigorousInvariantMeasures.VarInterval <- RigorousInvariantMeasures.L1: A = 0.9523809523809524, B = 3.8095238095238098), DFLYCoefficients(RigorousInvariantMeasures.VarInterval <- RigorousInvariantMeasures.L1: A = 0.9478672985781992, B = 3.7914691943127967))
````

````julia
RigorousInvariantMeasures.invariant_measure_strong_norm_bound(B, E1),
RigorousInvariantMeasures.invariant_measure_strong_norm_bound(B, E2)
````

````
(80.00000000000011, 72.72727272727292)
````

The two discretized operators, and an upper bound for the ``L^1`` norm of the difference of
their matrices:

````julia
Q1 = DiscretizedOperator(B, E1)
Q2 = DiscretizedOperator(B, E2)
opnormbound(B, L1, Q1.L - Q2.L)
````

````
2.000000000000682
````

The certified bound for ``W(0.11)``: the norms of the powers of `Q2`, the approximate
density and the ``L^1`` distance from the invariant density.

````julia
norms = powernormbounds(B, E2; Q = Q2)
w = invariant_vector(B, Q2)
error = distance_from_invariant(B, E2, Q2, w, norms)
@show length(norms) error
````

````
3.510898551505779
````

````julia
p1 = plot(E2; title = "Wmap(0.11)", legend = false)
p2 = plot(B, w; title = "density, L¹ error ≤ $(round(error; sigdigits = 3))")
plot!(p2, B, error, w)
plot(p1, p2; layout = (1, 2), size = (900, 350))
````
![](W_map-10.svg)

