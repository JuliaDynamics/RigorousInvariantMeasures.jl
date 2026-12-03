# The two-grid estimate on four maps

```@raw html
<!-- source: examples/two_grid.jl sha256: adb913ffc7ffbd0e827165ceec46eb12d17e1b1b848d6c614e58b9f446c3ef79 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:11 UTC, in 34.7 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/two_grid.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/two_grid.jl), SHA-256 `adb913ffc7ffbd0e827165ceec46eb12d17e1b1b848d6c614e58b9f446c3ef79`.


For a map ``T`` and a projection on `n` elements, `powernormbounds` bounds the norms of the
powers of the discretized operator ``Q`` on the space of average zero, and
`distance_from_invariant` turns them into a certified bound on the distance between the
computed fixed point ``w`` and the invariant density of ``Q``'s limit, in the weak norm of
the basis. The two-grid (coarse-fine) strategy computes those norms once on a coarse
partition and carries them to a fine one with `finepowernormbounds`, so that only the fine
fixed point has to be computed on the fine partition [GalatoloEtAl2023](@cite).

    julia --project=examples examples/two_grid.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using Plots
````

One run: the bounds on the coarse partition, then on the fine one from the coarse norms.
`error` is the certified bound on the distance from the invariant density, in the weak norm
of the basis (``L^1`` for `Ulam`, ``L^∞`` for `Hat`); the curves are the midpoints of `w`.

````julia
function two_grid(D, B, B_fine)
    Q = DiscretizedOperator(B, D)
    norms = powernormbounds(B, D; Q = Q)
    w = invariant_vector(B, Q)
    error = distance_from_invariant(B, D, Q, w, norms)

    Q_fine = DiscretizedOperator(B_fine, D)
    normQ_fine = opnormbound(B_fine, weak_norm(B_fine), Q_fine)
    norms_fine = finepowernormbounds(B, B_fine, D, norms; normQ_fine = normQ_fine)
    w_fine = invariant_vector(B_fine, Q_fine)
    error_fine = distance_from_invariant(B_fine, D, Q_fine, w_fine, norms_fine)
    return (; w, error, w_fine, error_fine)
end

function show_run(D, B, B_fine, r; map_plot)
    println("n = $(length(B)): error ≤ $(r.error);  n = $(length(B_fine)): error ≤ $(r.error_fine)")
    p2 = plot(B, r.w; title = "n = $(length(B))")
    plot!(p2, B, r.error, r.w)
    p3 = plot(B_fine, r.w_fine; title = "n = $(length(B_fine))")
    plot!(p3, B_fine, r.error_fine, r.w_fine)
    return plot(map_plot, p2, p3; layout = (1, 3), size = (1000, 300))
end
````

````
show_run (generic function with 1 method)
````

## The map ``17x/5 \bmod 1``, Ulam basis

A piecewise linear map that is not Markov.

````julia
D = mod1_dynamic(x -> 17 // 5 * x)
B, B_fine = Ulam(1024), Ulam(2^16)
r = two_grid(D, B, B_fine)
show_run(D, B, B_fine, r; map_plot = plot(D; title = "T(x) = 17x/5 mod 1", legend = false))
````
![](two_grid-6.png)

## A perturbation of ``4x \bmod 1``, piecewise linear (hat) basis

``T(x) = 4x + \sin(8\pi x)/100 \bmod 1``; the weak norm of `Hat` is ``L^\infty``, so the
error is drawn as a band.

````julia
D = mod1_dynamic(x -> 4x + RigorousInvariantMeasures.sinpi(8x) / 100)
B, B_fine = Hat(1024), Hat(2^16)
r = two_grid(D, B, B_fine)
show_run(D, B, B_fine, r; map_plot = plot(D; title = "T(x) = 4x + sin(8πx)/100 mod 1", legend = false))
````
![](two_grid-8.png)

## The third iterate of the Lanford map, Ulam basis

``T_0(x) = 2x + x(1-x)/2 \bmod 1``; its third iterate is taken because a Lasota-Yorke
inequality with contraction ``A < 1`` holds for it. The composed map is drawn by composing
the branches of ``T_0``.

````julia
D0 = mod1_dynamic(x -> 2 * x + 0.5 * x * (1 - x))
D = D0 ∘ D0 ∘ D0
B, B_fine = Ulam(1024), Ulam(2^16)
r = two_grid(D, B, B_fine)
T3(x) = RigorousInvariantMeasures.plottable(D0, RigorousInvariantMeasures.plottable(D0, RigorousInvariantMeasures.plottable(D0, x)))
show_run(D, B, B_fine, r; map_plot = plot(T3, 0, 1; title = "T₀³, T₀(x) = 2x + x(1-x)/2", legend = false))
````
![](two_grid-10.png)

## A piecewise linear map that is not Markov, Ulam basis

``T(x) = 5x/2`` on ``[0, 1/4]`` and ``4x - k`` on ``[k/4, (k+1)/4]``, ``k = 1, 2, 3``. With a
coarse partition of 1024 cells the two-grid bound does not contract on fine partitions of
``2^{14}`` cells or more; 2048 cells are used.

````julia
D = PwMap([x -> 2.5 * x, x -> 4 * x - 1, x -> 4 * x - 2, x -> 4 * x - 3],
          [interval(0), interval(0.25), interval(0.5), interval(0.75), interval(1)])
B, B_fine = Ulam(2048), Ulam(2^16)
r = two_grid(D, B, B_fine)
show_run(D, B, B_fine, r; map_plot = plot(D; title = "T(x), non-Markov", legend = false))
````
![](two_grid-12.png)

