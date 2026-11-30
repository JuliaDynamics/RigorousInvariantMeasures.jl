# Noise kernel and noise-specialized estimates

Two kernels discretize additive uniform noise on the Ulam basis, each with a periodic
(circle) and a reflecting (interval) boundary condition: `UniformKernelUlam`, the flat
window of `2l+1` cells (`UniformKernelUlamPeriodic(B, l)`, `UniformKernelUlamReflecting(B, l)`),
and `UlamProjectedUniformKernel`, the operator `π N_ξ π` for the uniform density of width
`ξ` (`UlamProjectedUniformKernelPeriodic(B, ξ)`, `UlamProjectedUniformKernelReflecting(B, ξ)`).

With a discretized operator `Q`, a kernel `K` forms `NoisyOperator(Q, K)`, on which
`powernormbounds`, `finepowernormbounds`, `invariant_vector`, `residualbound` and
`distance_from_invariant` dispatch:

```julia
QK = NoisyOperator(DiscretizedOperator(B, D), UniformKernelUlamReflecting(B, l))
norms = powernormbounds(B, QK)
w = invariant_vector(B, QK; iter = 30)
err = distance_from_invariant(B, QK, w, norms)
```

The names `powernormboundsnoise`, `finepowernormboundsnoise`, `invariant_vector_noise` and
`distance_from_invariant_noise` are deprecated and forward to these methods.

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["NoiseKernel.jl", "UniformNoiseUlam.jl"]
```

## A posteriori noise error estimates

The routines below produce data-dependent error bounds for systems with
additive uniform noise, exploiting the actually-computed density vector
to obtain tighter bounds than the generic DFLY-based
`distance_from_invariant` on a `NoisyOperator`.

```@autodocs
Modules = [RigorousInvariantMeasures]
Pages = ["NoiseSpecializedEstimate.jl"]
```

## Visualisation (extension)

```@docs
RigorousInvariantMeasures.plot_noisy_system
```
