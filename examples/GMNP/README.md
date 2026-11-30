# Reproduction scripts of Galatolo, Monge, Nisoli, Poloni (2023)

S. Galatolo, M. Monge, I. Nisoli, F. Poloni, *A general framework for the rigorous
computation of invariant densities and the coarse-fine strategy*, Chaos, Solitons &
Fractals 170 (2023) 113329, doi:10.1016/j.chaos.2023.113329 (`GalatoloEtAl2023` in
`docs/src/refs.bib`).

These are the scripts behind the numerical experiments of §9 of that paper, kept at the
paper's sizes. They are plain scripts: the documentation does not run them. The map from
script to figure below was established by matching the maps and the plot layouts against the
captions of the paper, not from a record in the repository.

| script | in the paper |
|---|---|
| `norm_bounds_kinds.jl` | Figs. 2 and 3: bounds on the norms of the powers from their sources, for ``4x + 0.01\sin(8\pi x)`` mod 1 |
| `norms_vs_dimension_plot.jl` | the computed bounds against the size of the Ulam basis, for the same map and for the Lanford map |
| `Lanford_Ulam.jl` | Fig. 5: error bounds and CPU time breakdown, the Lanford map (35) |
| `175_nonlinear_ulam.jl` | Fig. 7: the same, the non-Markov map (36) |
| `4x_perturbed_Ulam.jl` | Fig. 9: the same, the ``4x`` perturbed map (37) |
| `LorenzMap.jl` | Fig. 11: the same, the third iterate of the Lorenz map (38), Ulam bases of ``2^{15}`` and ``2^{18}`` cells |
| `time_convergence_plot2.jl` | Figs. 6, 8, 10, 12: error bound against time for various coarse and fine sizes |
| `compute_lyapunov.jl`, `computing_Lyapunov_examples.jl` | §9: the enclosures of the Lyapunov exponents of the Lanford, non-Markov and ``4x`` perturbed maps (``2^{15}`` coarse cells; ``2^{25}`` and ``2^{30}`` fine cells) |
| `compute_lyapunov_Lorenz.jl` | §9.4: the Lyapunov exponent of the third iterate of the Lorenz map |
| `regression_tests.jl` | assembly and Lasota-Yorke timings and accuracy for several maps, to compare revisions of the package |
| `warmup.jl` | a small run included by the timing scripts, so that compilation is not timed |
| `prepare_latex.jl` | `include`s the script given as its argument |

## Running them

From the repository root, in the examples environment:

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
GKSwstype=100 julia --project=examples examples/GMNP/<script>.jl
```

The order is `warmup.jl` (also included by the timing scripts), `regression_tests.jl`,
`time_convergence_plot2.jl`, `prepare_latex.jl`; the figure scripts and the Lyapunov scripts
can be run on their own. The scripts write their output (PDF and PNG figures, `.jld` and
`.juliaserialize` files, `regressions_<date>.txt`) into the current directory, so run them
from the directory that should receive it.

For the time the Lyapunov computations take, the paper reports 1476 s for the Lanford map
with ``2^{11}`` and ``2^{25}`` cells.
