# The induced Liverani-Saussol-Vaienti map

```@raw html
<!-- source: examples/Induced_LSV.jl sha256: 467fb3c9da7e92a9f84b08aaf4b85b0513878593c0812b2fb35650a877475759 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:13 UTC, in 8.1 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/Induced_LSV.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/Induced_LSV.jl), SHA-256 `467fb3c9da7e92a9f84b08aaf4b85b0513878593c0812b2fb35650a877475759`.


The Liverani-Saussol-Vaienti map ``x \mapsto x(1 + (2x)^\alpha)`` on ``[0, 1/2]``,
``2x - 1`` on ``[1/2, 1]``, has a neutral fixed point at ``0``. Its first return map to
``[1/2, 1]`` is uniformly expanding with countably many branches. The package approximates
it by its first ``k`` branches and a linear last one, rescaled to ``[0, 1]``
(`RescaledApproxInducedLSV`, in `src/PwMapInducedLSV.jl`); this is the map studied here,
with ``\alpha = 1/2`` and ``k = 15``. The bounds below are for that approximation, not for the
return map itself.

    julia --project=examples examples/Induced_LSV.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

D = RigorousInvariantMeasures.RescaledApproxInducedLSV(0.5, 15)
````

````
RigorousInvariantMeasures.ComposedDynamic((RigorousInvariantMeasures.ComposedDynamic((Piecewise-defined dynamic with 1 branches, Piecewise-defined dynamic with 16 branches), Piecewise-defined dynamic with 16 branches), Piecewise-defined dynamic with 1 branches), Piecewise-defined dynamic with 16 branches)
````

The coarse partition: norms of the powers of ``Q`` on the space of average zero, the
computed fixed point and the certified ``L^1`` distance from the invariant density of ``Q``'s
limit.

````julia
B = Ulam(128)
Q = DiscretizedOperator(B, D)
norms = powernormbounds(B, D; Q = Q)
w = invariant_vector(B, Q)
error = distance_from_invariant(B, D, Q, w, norms)
````

````
0.6120004520809547
````

The fine partition, with the norms carried from the coarse one.

````julia
B_fine = Ulam(1024)
Q_fine = DiscretizedOperator(B_fine, D)
norms_fine = finepowernormbounds(B, B_fine, D, norms;
                                 normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine))
w_fine = invariant_vector(B_fine, Q_fine)
error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)
println("n = $(length(B)): L¹ error ≤ $error;  n = $(length(B_fine)): L¹ error ≤ $error_fine")

p1 = plot(B, w; title = "n = $(length(B))")
plot!(p1, B, error, w)
p2 = plot(B_fine, w_fine; title = "n = $(length(B_fine))")
plot!(p2, B_fine, error_fine, w_fine)
plot(p1, p2; layout = (1, 2), size = (800, 300))
````
![](Induced_LSV-6.svg)

