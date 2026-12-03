# Three maps with uniform noise

```@raw html
<!-- source: examples/noisy_visualization.jl sha256: bf172e931ec5c0449d4d01b925423141fdb9ebd4b0fe4b72e2e4d20d90f30600 -->
```
!!! info "Rendered output"
    Run on nighthawk on 2026-12-01 10:13 UTC, in 1.4 s, with Julia 1.13.3, 1 Julia threads and 64 BLAS threads, at commit 7fde82b of the repository. Source: [`examples/noisy_visualization.jl`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/7fde82b1024f279453253b7a84b6be4cb8a6f295/examples/noisy_visualization.jl), SHA-256 `bf172e931ec5c0449d4d01b925423141fdb9ebd4b0fe4b72e2e4d20d90f30600`.


`plot_noisy_system` draws, for a map ``T`` with additive uniform noise discretized on the
Ulam basis: the cloud of points ``(x, T(x) + \xi_n)``, the stationary density computed by
the power iteration of `invariant_vector` on the noisy operator, and the eigenvalues of the
midpoint of the discretized transfer operator. Nothing here is certified: the density is a
floating-point fixed point and the spectrum comes from `eigen`.

The kernel `UniformKernelUlamPeriodic(B, l)` averages over a window of ``2l+1`` of the ``k``
cells, a support of width ``(2l+1)/k``.

    julia --project=examples examples/noisy_visualization.jl

````julia
using RigorousInvariantMeasures
using IntervalArithmetic
using Plots

function noisy_plot(D; k = 256, l = 64)
    B = Ulam(k)
    K = UniformKernelUlamPeriodic(B, l)
    Q = DiscretizedOperator(B, D)
    w = invariant_vector(B, NoisyOperator(Q, K); iter = 100)
    return plot_noisy_system(D, K, w, mid(Q).L; n_samples = 100, n_points = 300)
end
````

````
noisy_plot (generic function with 1 method)
````

## A perturbation of ``4x \bmod 1``

``T(x) = 4x + \sin(2\pi x)/10 \bmod 1``.

````julia
noisy_plot(mod1_dynamic(x -> 4x + 0.1 * RigorousInvariantMeasures.sinpi(2x); full_branch = true))
````
![](noisy_visualization-4.png)

## The Lorenz map

`Lorenz()`, with ``\theta = 109/64`` and ``\alpha = 51/64``.

````julia
noisy_plot(Lorenz())
````
![](noisy_visualization-6.png)

## The Belousov-Zhabotinsky map

`BZ()`, the three-branch model of the Belousov-Zhabotinsky reaction.

````julia
noisy_plot(BZ())
````
![](noisy_visualization-8.png)

