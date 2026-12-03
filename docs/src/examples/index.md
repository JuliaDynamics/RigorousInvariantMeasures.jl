# Examples

Each example is a script in
[`examples/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples),
written for [Literate.jl](https://github.com/fredrikekre/Literate.jl). The pages below were
produced by running it with `docs/render_examples.jl`; each records the SHA-256 of its source,
the commit, the Julia version, the machine and the run time, and the documentation build checks
that the source has not changed since. To run one yourself, from the repository root:

```
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
GKSwstype=100 julia --project=examples examples/<file>.jl
```

| example | what it shows | what it certifies | run time |
|---|---|---|---|
| [two_grid](two_grid.md) | The two-grid estimate on four maps, Ulam and hat bases | the L¹ (Ulam) or L∞ (hat) distance between the computed and the invariant density, on the coarse and on the fine partition | 34.7 s on nighthawk |
| [W_map](W_map.md) | A piecewise linear W-shaped map with non-full branches | the L¹ distance between the computed and the invariant density | 4.3 s on nighthawk |
| [Pw_NonMarkov_Ulam](Pw_NonMarkov_Ulam.md) | The sources of the bounds on the norms of the powers, on a nonlinear non-Markov map | the norms of the powers, and the L¹ distance from the invariant density | 2.9 s on nighthawk |
| [Induced_LSV](Induced_LSV.md) | The induced Liverani-Saussol-Vaienti map (its approximation by finitely many branches) | the L¹ distance from the invariant density of the approximating map | 8.1 s on nighthawk |
| [lyapunov_lanford](lyapunov_lanford.md) | The Lyapunov exponent of the Lanford map | an enclosure of the Lyapunov exponent | 3.4 s on nighthawk |
| [noisy_system_finer_estimate](noisy_system_finer_estimate.md) | A map with additive uniform noise: the generic and the a posteriori bound | two bounds on the L¹ distance from the stationary density | 2.0 s on nighthawk |
| [noisy_visualization](noisy_visualization.md) | Three maps with uniform noise: point cloud, density, spectrum | nothing: the density and the spectrum are floating-point | 1.4 s on nighthawk |
| [dfly_comparison](dfly_comparison.md) | The Lasota-Yorke inequalities for the variation, side by side, on six maps | the pairs (A, B) of each inequality, or the reason it does not apply | 62.4 s on nighthawk |
| [drill_map](drill_map.md) | The drill map at Λ = 3: its invariant interval, the Rychlik inequality for T⁴, the density on J | a Lasota-Yorke pair for T⁴, and the L¹ distance between the computed and the invariant density | 559.3 s on nighthawk |
| [BZMap](BZMap.md) | The Belousov-Zhabotinsky map: its Ulam matrix, and its constants A, C and b | enclosures of A and C, and by a Krawczyk test the unique b in a box | 3.3 s on nighthawk |
| [2DContractingLorenz](2DContractingLorenz.md) | The one-dimensional map of the contracting Lorenz flow | nothing: the map is not expanding | 0.5 s on nighthawk |
| [4x_perturbed_Fourier_coarse_fine_resolvent](4x_perturbed_Fourier_coarse_fine_resolvent.md) | Coarse-fine certification on the circle: power norms and resolvents | bounds on the fine weak resolvent and on the distance between Riesz projectors | 250.3 s on nighthawk |
| [resolvent_lift](resolvent_lift.md) | The resolvent at 1, Fourier and Legendre: the L² Galerkin matrix lifted to the transfer operator | the L² resolvent of the Galerkin matrix at 1 on mean zero, the strong resolvent of the transfer operator at 1 on mean zero, and the L² resolvent of the matrix on a grid of the plane | 153.7 s on nighthawk |

The scripts of the numerical experiments of [GalatoloEtAl2023](@cite) are in
[`examples/GMNP/`](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/tree/main/examples/GMNP),
at the paper's sizes; their
[README](https://github.com/JuliaDynamics/RigorousInvariantMeasures.jl/blob/main/examples/GMNP/README.md)
maps each script to its figure. They are not rendered here.
