# Examples

The scripts below are in the directory
[`examples/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples)
of the repository. They have their own environment, `examples/Project.toml`, which develops
the package from the parent directory and adds the plotting and I/O packages the scripts
load; from the repository root,

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples examples/<file>.jl
```

as [`examples/README.md`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/main/examples/README.md)
says. Scripts that plot should be run with `GKSwstype=100` in the environment when no
display is available.

## Invariant densities with the coarse-fine scheme

Each of these assembles the operator on a coarse basis, bounds the norms of its powers with
[`powernormbounds`](@ref), carries them to a finer basis with
[`finepowernormbounds`](@ref), and bounds the distance from the invariant density with
[`distance_from_invariant`](@ref) and [`distance_from_invariant_residual`](@ref).

- `4x_perturbed_Ulam.jl`: the map ``4x + \sin(8\pi x)/100`` modulo 1, Ulam basis.
- `4x_perturbed_Hat.jl`: the same map, hat basis.
- `Lanford_Ulam.jl`: the Lanford map ``2x + x(1-x)/2`` modulo 1, Ulam basis.
- `Lanford_Hat.jl`: the third iterate of the Lanford map; the script builds an Ulam basis,
  despite its name.
- `175_ulam.jl`: the map ``17x/5`` modulo 1, Ulam basis.
- `175_nonlinear_ulam.jl`: a non-Markov piecewise map with four branches, defined with
  [`PwMap`](@ref), Ulam basis.
- `PwLinear_NonMarkov_Ulam.jl`: the piecewise linear non-Markov map with slopes 2.5 and 4,
  Ulam basis.
- `LorenzMap.jl`: the third iterate of the one-dimensional Lorenz map, Ulam bases of size
  ``2^{15}`` and ``2^{18}``; it saves `Lorenz.png`.

## Other bounds on the norms of the powers

- `Pw_NonMarkov_Ulam.jl`: the non-Markov map of `175_nonlinear_ulam.jl`, with the bounds on
  the norms of the powers taken by hand as the minimum of the trivial, the computational,
  the DFLY and (on the fine grid) the two-grid bounds.
- `Induced_LSV.jl`: the same steps as `Pw_NonMarkov_Ulam.jl` for an induced
  Liverani-Saussol-Vaienti map, `ApproxInducedLSV(0.5, 15)`.
- `4x_perturbed_Fourier_coarse_fine_resolvent.jl`: the circle map
  ``2x + \sin(2\pi x)/(4\pi)`` with Fourier bases (it loads `FFTW` and `Symbolics`),
  comparing the coarse-fine bound on the norms of the powers with a coarse-fine bound on the
  resolvent.

## Lyapunov exponents

- `computing_Lyapunov_examples.jl`, `compute_lyapunov.jl`: the Lyapunov exponent of the
  Lanford map, of the perturbed ``4x`` map and (in `compute_lyapunov.jl`) of the non-Markov
  map, integrating the logarithm of the derivative against the approximate invariant density
  and its error bound with `integrateobservable`.
- `compute_lyapunov_Lorenz.jl`: the same for the third iterate of the Lorenz map.

## Systems with additive noise

- `noisy_system_finer_estimate.jl`: the perturbed ``4x`` map with uniform noise on the
  interval with reflecting boundary, the kernel `π N_ξ π`; it computes
  [`distance_from_invariant`](@ref) on a [`NoisyOperator`](@ref) and the a posteriori bound
  [`noise_error_aposteriori`](@ref) and compares them.
- `noisy_system_visualization.jl`, `Lorenz_noisy_visualization.jl`,
  `BZ_noisy_visualization.jl`: a map with uniform noise on the circle (a perturbed ``4x``
  map, the Lorenz map, the Belousov-Zhabotinsky map), plotted with `plot_noisy_system`.

## Norms of powers and timings

- `norm_bounds_kinds.jl`: the trivial bound ``\|Q\|^k``, the computational and the DFLY
  bounds on ``\|Q^k|_U\|`` and their refined minimum, plotted for the perturbed ``4x`` map with a hat basis.
- `norms_vs_dimension_plot.jl`: the computed bounds on ``\|Q^k|_U\|`` against the size of
  the Ulam basis; it calls `Mod1Dynamic`, which the package no longer defines (the
  constructor is now [`mod1_dynamic`](@ref)).
- `time_convergence_plot2.jl`: timings and error bounds against the size of the basis for
  several of the maps above; it serializes its results and saves PDF plots.
- `regression_tests.jl`: timings and accuracy of assembly and DFLY for several maps, written
  to a file named with the current time, to compare revisions of the package.

## Other files

- `BZMap.jl`: assembles the Ulam operator of the Belousov-Zhabotinsky map `BZ()`.
- `2DContractingLorenz.jl`: defines the one-dimensional map of the contracting Lorenz flow
  as a [`PwMap`](@ref).
- `warmup.jl`: a small run included by the timing scripts, so that compilation is not timed.
- `prepare_latex.jl`: includes the example given as its argument.
