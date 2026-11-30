# Examples

The examples are in the directory
[`examples/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples)
of the repository, written for [Literate.jl](https://github.com/fredrikekre/Literate.jl): each
is a Julia script whose comments are the text of its page. They have their own environment,
`examples/Project.toml`, which develops the package from the parent directory; from the
repository root,

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
GKSwstype=100 julia --project=examples examples/<file>.jl
```

The pages that follow are generated from the scripts when the documentation is built, and
all but one are run in the build, so their output and figures are those of the current
version of the package:

- [The two-grid estimate on four maps](generated/two_grid.md)
- [The pieces of the norm bounds, on a nonlinear non-Markov map](generated/Pw_NonMarkov_Ulam.md)
- [The induced Liverani-Saussol-Vaienti map](generated/Induced_LSV.md)
- [The Lyapunov exponent of the Lanford map](generated/lyapunov_lanford.md)
- [A noisy map: the generic bound and the a posteriori bound](generated/noisy_system_finer_estimate.md)
- [Three maps with uniform noise](generated/noisy_visualization.md)
- [The Belousov-Zhabotinsky map](generated/BZMap.md)
- [The one-dimensional map of the contracting Lorenz flow](generated/2DContractingLorenz.md)
- [Coarse-fine certification on the circle](generated/4x_perturbed_Fourier_coarse_fine_resolvent.md):
  shown and not run, since it takes about four minutes.

The scripts of the numerical experiments of [GalatoloEtAl2023](@cite) are in
[`examples/GMNP/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples/GMNP),
at the paper's sizes, with a README mapping each script to its figure; they are not run here.
